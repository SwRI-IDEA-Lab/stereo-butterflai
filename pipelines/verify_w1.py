#!/usr/bin/env python
"""Independent cross-checks of the W1 cube.

`w1_report_numbers.py` describes the products.  This script tries to break
them.  Nothing here checks a W1 product against another W1 product: every
expected value comes from somewhere W1 did not write --

  * the three real frames committed as a W0 fixture, downloaded separately
    before any of this code existed, with their own recorded sha256 and
    their own recorded native quiet-Sun level;
  * the one-frame-per-year table measured during scoping (research_notes/),
    which used the whole map rather than |lat| <= 60 -- so the comparison is
    run on the whole map, and the two definitions are reported side by side;
  * the era definitions in config, which assert what the longitude coverage
    of each era is supposed to be.

Exit status is 0 only if every check passes.

    python pipelines/verify_w1.py
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from stereo_butterflai import grid, provenance                  # noqa: E402
from stereo_butterflai import reduce as rd                      # noqa: E402
from stereo_butterflai.config import load_config                # noqa: E402
from stereo_butterflai.io import fits_map, store, tables        # noqa: E402

# The one-frame-per-year scoping table, research_notes/STEREO EUV active
# region tracking/own_data_measurements.md section 12.  Whole-map median and
# p99 in DN/s, and the longitude gap within |lat| < 45, as printed there.
SCOPING = {
    "2011-06-01": (373, 1487, 0.00),
    "2012-06-01": (375, 1800, 0.00),
    "2013-06-01": (354, 1479, 0.00),
    "2014-06-01": (336, 1476, 0.00),
    "2015-12-01": (316, 1238, 3.69),
}

# D14: the single science-era frame whose missing wedge arrives as NaN.
D14_FRAME = "2013-03-11 12:06:15+00:00"

# D15: the two frames whose missing wedge arrives as near-zero noise instead,
# which no NaN-based guard can see.  Widths in degrees of longitude.
# Wedge widths in degrees of longitude, measured on the native grid, and the
# quiet-Sun median each frame reported BEFORE the floor was applied.
D15_FRAMES = {"2012-03-25 00:06:15+00:00": (125.2, 299.98),
              "2011-10-27 00:16:15+00:00": (103.2, 346.06)}


class Checker:
    def __init__(self) -> None:
        self.failed: list[str] = []

    def __call__(self, ok: bool, msg: str) -> None:
        print(("  PASS  " if ok else "  FAIL  ") + msg)
        if not ok:
            self.failed.append(msg)

    def section(self, title: str) -> None:
        print(f"\n--- {title} " + "-" * max(0, 62 - len(title)))


def native_of(path: Path) -> np.ndarray:
    arr, _ = fits_map.read_native(path)
    return arr


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cube", type=Path, default=None)
    a = ap.parse_args()

    cfg = load_config()
    cubes = ROOT / cfg.paths["cubes"]
    cube = a.cube or cubes / "euv304_harvest_0p4.zarr"
    raw = ROOT / cfg.paths["raw_fits"]

    ds = store.open_cube(cube)
    fr = tables.read_table(cube.parent / (cube.stem + ".frames.parquet"))
    t = pd.to_datetime(fr.t_obs, utc=True)
    c = Checker()

    # ------------------------------------------------------------------
    c.section("1. the committed W0 fixture, against the mirror and the cube")
    meta = json.loads((ROOT / "tests/fixtures/real/frames_1deg.json").read_text())
    fx = np.load(ROOT / "tests/fixtures/real/frames_1deg.npz")
    for i, f in enumerate(meta["frames"]):
        p = raw / f["name"]
        c(provenance.file_sha256(p) == f["source_sha256"],
          f"{f['name']}: mirrored bytes == W0's separate download (sha256)")
        arr = native_of(p)
        c(np.array_equal(rd.block_mean(rd.trim_native(arr), block=meta["block"]),
                         fx["data"][i], equal_nan=True),
          f"{f['name']}: re-reduced at 1 deg/px is bitwise the committed fixture")
        j = int(np.flatnonzero(t == pd.Timestamp(f["t_obs"]))[0])
        c(np.array_equal(rd.to_working(arr), ds["euv304"].values[j], equal_nan=True),
          f"{f['name']}: re-reduced at 0.4 deg/px is bitwise cube row {j}")
        c(abs(float(fr.quiet_sun_native.iloc[j]) - f["native_quiet_sun"]) < 1e-3,
          f"{f['name']}: quiet_sun_native == W0's {f['native_quiet_sun']:.3f}")

    # ------------------------------------------------------------------
    c.section("2. the scoping table (whole-map statistics, by its definition)")
    print("     scoping used the WHOLE map; the catalogue's quiet_sun uses")
    print("     |lat| <= 60.  Both are printed so the offset stays visible.")
    for d, (qs, p99, gap) in SCOPING.items():
        m = fr[t.dt.strftime("%Y-%m-%d") == d]
        if m.empty:
            c(False, f"{d}: present in the cube")
            continue
        row = m.iloc[0]
        arr = native_of(raw / Path(row.path).name)
        whole_med = float(np.nanmedian(arr))
        whole_p99 = float(np.nanpercentile(arr, 99))
        c(abs(whole_med - qs) <= 1.0,
          f"{d}: whole-map median {whole_med:7.2f} vs scoping {qs}"
          f"   (|lat|<=60 reads {row.quiet_sun_native:.2f}, "
          f"{(row.quiet_sun_native/whole_med - 1)*100:+.1f}%)")
        c(abs(whole_p99 - p99) / p99 <= 0.01,
          f"{d}: whole-map p99    {whole_p99:7.1f} vs scoping {p99}")
        c(abs(row.lon_gap_frac * 100 - gap) <= 0.5,
          f"{d}: longitude gap    {row.lon_gap_frac*100:5.2f}% vs scoping {gap}%")

    # ------------------------------------------------------------------
    c.section("3. the era claim: the science window is longitude-complete")
    sci = fr[fr.era == "science"]
    bad = sci[sci.lon_gap_frac > 0]
    want = sorted([D14_FRAME] + list(D15_FRAMES))
    c(sorted(pd.to_datetime(bad.t_obs, utc=True).astype(str)) == want,
      f"exactly three science frames have a longitude gap, and they are the "
      f"D14 and D15 frames ({len(bad)} found)")
    clean = sci[sci.lon_gap_frac == 0]
    c(len(clean) == len(sci) - 3,
      f"the other {len(clean)} science frames read exactly 0.00% gap")
    c(bool(bad.qc_flags.apply(lambda f: "partial_coverage" in f).all()),
      "all three are flagged partial_coverage, not silently included")
    jun = clean[pd.to_datetime(clean.t_obs, utc=True).dt.month == 6]
    c((jun.lon_gap_frac == 0).all(),
      f"all {len(jun)} June science frames read 0.00%, as scoping found")

    # ------------------------------------------------------------------
    c.section("4. D15: a missing observer written as near-zero noise, not NaN")
    flagged = fr[fr.qc_flags.apply(lambda f: "low_signal_wedge" in f)]
    got = dict(zip(pd.to_datetime(flagged.t_obs, utc=True).astype(str),
                   flagged.low_signal_wedge_deg.round(1)))
    c(got == {k: v[0] for k, v in D15_FRAMES.items()},
      f"exactly the two known D15 frames carry the flag, at the known widths: "
      f"{got}")
    tt = pd.to_datetime(fr.t_obs, utc=True).astype(str)
    for stamp, (deg, before) in D15_FRAMES.items():
        r = fr[tt == stamp].iloc[0]
        # The whole point of D15: the wedge is FINITE.  A frame genuinely
        # missing a third of the Sun as NaN would read nan_frac ~ 0.3; these
        # read the same ~0.01% as a perfectly healthy frame, which is exactly
        # why every NaN-based guard passed them.
        c(float(r.nan_frac) < 0.001,
          f"{stamp[:16]}: NaN fraction {r.nan_frac*100:.3f}% -- normal, "
          f"while {deg:.1f} deg of longitude carries no signal")
        c(abs(r.quiet_sun - before) > 50,
          f"{stamp[:16]}: quiet Sun now {r.quiet_sun:.1f} DN/s, was "
          f"{before:.1f} before the floor -- a {100*(r.quiet_sun/before-1):+.0f}% "
          f"correction to every threshold on this frame")
        c(bool(r.lon_gap_frac > 0),
          f"{stamp[:16]}: the wedge now shows as a {r.lon_gap_frac*100:.1f}% "
          f"longitude gap, where it previously read 0.00%")
    c(float(fr[~fr.index.isin(flagged.index)].low_signal_wedge_deg.max()) == 0.0,
      "every other frame in the harvest measures a 0.0 deg wedge")
    n_low = int((fr.low_signal_frac > 0).sum())
    c(n_low == 63,
      f"{n_low} frames carry any sub-floor pixel at all on the native grid "
      f"(2 wedges; the rest are specks of a few pixels)")

    # ------------------------------------------------------------------
    c.section("5. coverage, against the data it describes")
    cov = ds["coverage"].values[:40]
    dat = ds["euv304"].values[:40]
    c(np.array_equal(cov == 0, np.isnan(dat)),
      "coverage == 0 exactly where the frame is NaN (40 real frames)")
    c(int(cov.max()) == rd.grid.BLOCK ** 2,
      f"coverage reaches the full {rd.grid.BLOCK**2} (max {cov.max()})")

    # ------------------------------------------------------------------
    c.section("6. the working/native offset the convention pins")
    ratio = fr.quiet_sun / fr.quiet_sun_native
    c(1.003 < ratio.mean() < 1.010,
      f"mean working/native quiet-Sun ratio {ratio.mean():.5f} in [1.003, 1.010]")
    c(ratio.min() > 1.0,
      f"the working grid reads high on every frame (min {ratio.min():.5f})")

    print()
    if c.failed:
        print(f"{len(c.failed)} CHECK(S) FAILED")
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
