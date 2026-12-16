#!/usr/bin/env python
"""Cross-check the PNG mirror against things the fetch did not write.

A re-run of the downloader's own completeness test would prove only that the
downloader is consistent with itself.  These checks compare the mirror with
the ARCHIVE LISTING, with the LEDGER, with SPICE, and with the FITS cube --
four records the fetch had no hand in.

    python pipelines/verify_pngs.py
    python pipelines/verify_pngs.py --markers 12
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

from stereo_butterflai import grid, runstate                          # noqa: E402
from stereo_butterflai.geometry import png_markers                    # noqa: E402
from stereo_butterflai.io import png_map                              # noqa: E402
from stereo_butterflai.provenance import file_sha256                  # noqa: E402

from _w3_common import science_frames                                 # noqa: E402
from _w6b_common import png_channel_mk, png_channels, png_dir         # noqa: E402

import harvest_pngs as HP                                             # noqa: E402

_N_PASS = 0
_N_FAIL = 0


def check(label: str, ok: bool, detail: str = "") -> None:
    global _N_PASS, _N_FAIL
    if ok:
        _N_PASS += 1
        print(f"  ok    {label}" + (f"  --  {detail}" if detail else ""))
    else:
        _N_FAIL += 1
        print(f"  FAIL  {label}" + (f"  --  {detail}" if detail else ""))


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--markers", type=int, default=8,
                    help="how many frames to cross-check against SPICE")
    ap.add_argument("--rehash", type=int, default=40,
                    help="how many files to re-hash against the ledger")
    ap.add_argument("--sample", type=int, default=0,
                    help="decode only this many files per channel (0 = all)."
                         " The DEFAULT is all: a mirror is verified whole or "
                         "it is not verified. Use this for a quick look "
                         "while a fetch is still running.")
    a = ap.parse_args()

    print("1. the mirror against the archive listing")
    idx = pd.read_parquet(HP.index_path())
    have = {}
    for w in png_channels:
        d = png_dir() / str(w)
        have[w] = {p.name for p in d.glob("m360_*.png")} if d.is_dir() else set()
        want = set(idx[idx.wavelength == w].name)
        extra = have[w] - want
        check(f"{w} A: every mirrored file is in the listing",
              not extra, f"{len(have[w])} of {len(want)} listed"
                         + (f", {len(extra)} NOT in the listing" if extra
                            else ""))
    total_have = sum(len(v) for v in have.values())
    check("the mirror is non-empty", total_have > 0, f"{total_have} files")

    print("\n2. every file decodes, with its panel where the panel belongs",
          flush=True)
    bad = []
    rows = []
    for w in png_channels:
        files = sorted((png_dir() / str(w)).glob("m360_*.png"))
        if a.sample:
            files = files[::max(1, len(files) // a.sample)][:a.sample]
        for p in files:
            ok, why = HP.check_png(p)
            if not ok:
                bad.append((p.name, why))
            rows.append({"name": p.name, "wavelength": w,
                         "bytes": p.stat().st_size, "ok": ok})
    check("0 bad", not bad,
          f"{len(rows)} checked{' (SAMPLED, not the whole mirror)' if a.sample else ''}"
          f", {len(bad)} bad" + ("" if not bad else f"; first: {bad[0]}"))
    rec = pd.DataFrame(rows)

    print("\n3. the ledger against the filesystem")
    led = runstate.read_ledger(HP.ledger_path())          # dict, keyed on path
    ldone = {k for k, r in led.items()
             if r.get("status") in ("done", "skipped")}
    on_disk = set(rec.name) if len(rec) else set()
    check("nothing the ledger calls done is missing from disk",
          ldone <= on_disk,
          f"{len(ldone)} in ledger, {len(ldone - on_disk)} missing")
    sha = {k: r["sha256"] for k, r in led.items() if r.get("sha256")}
    if sha and len(rec):
        pick = list(sha)[::max(1, len(sha) // max(1, a.rehash))][:a.rehash]
        wrong = []
        for n in pick:
            w = int(n.rsplit("_", 1)[1][:3])
            f = png_dir() / str(w) / n
            if f.exists() and file_sha256(f) != sha[n]:
                wrong.append(n)
        check("re-hashing a sample reproduces the ledger's sha256",
              not wrong, f"{len(pick)} re-hashed, {len(wrong)} differ")
    elif ldone:
        check("the ledger records a sha256 for its files",
              bool(sha), "rows present but none carries a sha256")
    else:
        check("the ledger is readable by runstate.read_ledger", False,
              "0 rows returned -- rows need `path` and `ok`, not `name` and "
              "`status` alone; re-run harvest_pngs to rewrite it")

    print("\n4. the palette inverts, and the sentinels are sentinels")
    if len(rec):
        sample = rec.sample(min(8, len(rec)), random_state=0)
        levels, ann, nocov = [], [], []
        for r in sample.itertuples():
            dec = png_map.decode(png_dir() / str(r.wavelength) / r.name)
            levels.append(dec.n_levels)
            ann.append(dec.frac_annotation)
            nocov.append(dec.frac_no_coverage)
        check("every sampled frame inverts to a monotone palette",
              min(levels) >= 64, f"levels {min(levels)}-{max(levels)}")
        check("annotation is a small fraction of the panel",
              max(ann) < 0.05, f"max {max(ann):.4f}")
        check("no-coverage is a small fraction (index 0 is a SENTINEL, "
              "not darkness)",
              max(nocov) < 0.20, f"max {max(nocov):.4f}")

    print("\n5. the burned-in sub-observer markers against SPICE")
    try:
        p304 = sorted((png_dir() / "304").glob("m360_*.png"))
        picks = p304[::max(1, len(p304) // max(1, a.markers))][:a.markers]
        seps = []
        for p in picks:
            meta = png_map.parse_png_name(p.name)
            dec = png_markers.decode_frame(p)
            dots = dec["families"].get("dot", [])
            if not dots:
                continue
            l0 = grid.L0(meta["t_obs"])
            d = min(abs(float(grid.lon_delta(c["lon"], l0))) for c in dots)
            seps.append(d)
        check("a burned-in marker sits near the SPICE sub-Earth longitude",
              bool(seps) and float(np.median(seps)) < 5.0,
              f"median |dlon| {np.median(seps):.2f} deg over {len(seps)} "
              f"frames" if seps else "no dot markers found")
    except Exception as e:                                    # noqa: BLE001
        check("the marker cross-check ran", False,
              f"{type(e).__name__}: {e}")

    print("\n6. the PNG epochs against the FITS cadence")
    sci = science_frames().reset_index(drop=True)
    if len(rec):
        t = pd.to_datetime([png_map.parse_png_name(n)["t_obs"]
                            for n in rec[rec.wavelength == 304].name],
                           utc=True)
        if len(t) > 2:
            gv = sci.t_obs.values.astype("datetime64[ns]").astype("int64")
            tv = t.values.astype("datetime64[ns]").astype("int64")
            o = np.argsort(gv)
            gs = gv[o]
            i = np.clip(np.searchsorted(gs, tv), 1, len(gs) - 1)
            pick = np.where(np.abs(gs[i - 1] - tv) <= np.abs(gs[i] - tv),
                            i - 1, i)
            dt = np.abs(gs[pick] - tv) / 3.6e12
            frac = float(np.mean(dt > 3.0))
            check("a substantial share of PNG epochs have NO FITS within 3 h",
                  frac > 0.2,
                  f"{100 * frac:.1f}% -- the 6-hourly product really is "
                  "denser than the 12-hourly one")

    print("\n7. 171 A is absent, and absent on purpose")
    check("171 is not in the fetch list", 171 not in png_channels,
          f"served: {sorted(png_channels)} "
          f"({', '.join(f'{w}={png_channel_mk[w]:.2f} MK' for w in png_channels)})")
    check("171 is not on disk", not (png_dir() / "171").is_dir(),
          "euvi_aia/171/ is a 404 at the archive")

    print(f"\n{_N_PASS} checks passed, {_N_FAIL} failed")
    return 1 if _N_FAIL else 0


if __name__ == "__main__":
    raise SystemExit(main())
