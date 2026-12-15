#!/usr/bin/env python
"""Is the centre-to-limb curve the same for the quiet Sun and for active regions?

Stage 2 fits epsilon on the **p10** quiet-Sun tracer, and stage 3 divides every
pixel by it.  That is only correct if all brightness levels obey one
centre-to-limb law.  This measures the law separately at a ladder of
percentiles, which is what decided the W3 gate: they do not.

Deliberately NOT part of the stage 1-4 chain, and deliberately not keyed on
the photometry section hash: adding percentiles to `photometry.tracer_variants`
would change that hash and declare the whole conditioned cube stale.  This is a
diagnostic over a frame sample, and it writes its own product.

    python pipelines/measure_clv_by_brightness.py [--stride 12]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai import grid                                   # noqa: E402
from stereo_butterflai.config import load_config                     # noqa: E402
from stereo_butterflai.io import fits_map, store                     # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest  # noqa: E402

from _w3_common import (atomic_write_table, cube_path,               # noqa: E402
                        geometry_cube_path, photometry_dir,
                        science_frames)

PERCENTILES = (10, 25, 50, 75, 90, 99)
MU_EDGES = np.arange(0.0, 1.0001, 0.05)
BANDS = {"lat_lt_15": 15.0, "lat_lt_50": 50.0}
MIN_PIXELS = 500          # per (frame, mu bin); below this the percentile is noise


def _ratio(col: np.ndarray, mu: np.ndarray, lo: float = 0.25) -> float:
    """Limb/centre ratio over mu >= lo, from the sampled bins only."""
    ok = np.isfinite(col) & (mu >= lo)
    return float(col[ok][0] / col[ok][-1]) if ok.sum() >= 3 else float("nan")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stride", type=int, default=12,
                    help="sample every Nth clean science frame")
    a = ap.parse_args()

    cfg = load_config()
    sci = science_frames(drop_flagged=True)
    sel = sci.iloc[::a.stride]
    cube = store.open_cube(cube_path())
    geom = store.open_cube(geometry_cube_path())
    lat = grid.working_lat()
    nb = len(MU_EDGES) - 1
    mid_t = sel.t_obs.iloc[len(sel) // 2]

    print(f"{len(sel)} of {len(sci)} clean science frames (stride {a.stride})")

    # acc[band][half][percentile][mu bin] -> list of per-frame percentiles
    acc = {b: {h: {p: [[] for _ in range(nb)] for p in PERCENTILES}
               for h in ("all", "first", "second")} for b in BANDS}

    for n, (_, r) in enumerate(sel.iterrows(), 1):
        i = int(r.frame_index)
        q = float(r.quiet_sun)
        if not np.isfinite(q) or q <= 0:
            continue
        img = fits_map._mask_low(cube.euv304.isel(time=i).values.astype("f4"))
        mu_f = geom.mu.isel(time=i).values
        half = "first" if r.t_obs < mid_t else "second"
        for bname, lim in BANDS.items():
            sel_lat = np.abs(lat) <= lim
            x = (img / q)[sel_lat]
            m = mu_f[sel_lat]
            ok = np.isfinite(x) & np.isfinite(m)
            x, m = x[ok], m[ok]
            w = np.digitize(m, MU_EDGES) - 1
            for b in range(nb):
                v = x[w == b]
                if v.size < MIN_PIXELS:
                    continue
                pv = np.percentile(v, PERCENTILES)
                for p, val in zip(PERCENTILES, pv):
                    acc[bname]["all"][p][b].append(val)
                    acc[bname][half][p][b].append(val)
        if n % 50 == 0:
            print(f"  {n}/{len(sel)}")

    centres = 0.5 * (MU_EDGES[1:] + MU_EDGES[:-1])
    rows = []
    for bname in BANDS:
        for half in ("all", "first", "second"):
            for b in range(nb):
                got = acc[bname][half][PERCENTILES[0]][b]
                if not got:
                    continue
                row = {"band": bname, "half": half, "mu_centre": centres[b],
                       "n_frames": len(got)}
                for p in PERCENTILES:
                    row[f"p{p}"] = float(np.median(acc[bname][half][p][b]))
                rows.append(row)
    d = pd.DataFrame(rows)
    out = photometry_dir() / "clv_by_percentile.parquet"
    atomic_write_table(d, out)

    print("\nlimb/centre ratio over mu in [0.25, 1]")
    print(f"  {'band':<12}{'half':<9}" +
          "".join(f"{'p' + str(p):>9}" for p in PERCENTILES))
    for bname in BANDS:
        for half in ("all", "first", "second"):
            g = d[(d.band == bname) & (d.half == half)].sort_values("mu_centre")
            if g.empty:
                continue
            print(f"  {bname:<12}{half:<9}" + "".join(
                f"{_ratio(g[f'p{p}'].to_numpy(), g.mu_centre.to_numpy()):>9.3f}"
                for p in PERCENTILES))

    print("\nThe quiet Sun brightens toward the limb; the brightest pixels do "
          "not.\nEpsilon is fitted on p10 and applied to every pixel, so an "
          "active region\nis divided by a correction its own brightness level "
          "does not obey.")

    write_manifest(photometry_dir() / "clv_by_percentile.manifest.json",
                   build_manifest(
                       step="W3", inputs=[cube_path(), geometry_cube_path()],
                       outputs=[out],
                       params={"stride": a.stride, "n_frames": int(len(sel)),
                               "percentiles": list(PERCENTILES),
                               "min_pixels_per_bin": MIN_PIXELS,
                               "note": "diagnostic: the CLV is brightness "
                                       "dependent, which is why a single "
                                       "quiet-Sun epsilon cannot condition "
                                       "active regions (W3 report 7)"}))
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
