#!/usr/bin/env python
"""Every number quoted in the W1 report, computed from the W1 products.

The report's claim is that nothing in it is typed in.  This script is what
makes that checkable: run it and compare.  It reads the frame manifest, the
slot table, the archive index and the cube, and prints one labelled line per
quoted quantity.

    python pipelines/w1_report_numbers.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from stereo_butterflai.config import config_hash, load_config   # noqa: E402
from stereo_butterflai.harvest import cadence, index            # noqa: E402
from stereo_butterflai.io import store, tables                  # noqa: E402

CUBE_NAME = "euv304_harvest_0p4.zarr"


def h(title: str) -> None:
    print(f"\n--- {title} " + "-" * max(0, 62 - len(title)))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cube", type=Path, default=None)
    a = ap.parse_args()

    cfg = load_config()
    cube = a.cube or (cfg.path("cubes") / CUBE_NAME)
    man = tables.read_table(cube.with_suffix(".frames.parquet")) \
                .sort_values("frame_index", ignore_index=True)
    slots = tables.read_table(cube.with_suffix(".slots.parquet"))
    idx = index.load_index(cfg.path("data_root") / "raw")
    ds = store.open_cube(cube)
    sci = man[man["era"] == "science"].reset_index(drop=True)

    h("config")
    print(f"config_hash                 {config_hash(cfg.raw)}")
    print(f"science era                 {cfg.era['science'].start} .. {cfg.era['science'].end}")
    print(f"harvest era                 {cfg.era['harvest'].start} .. {cfg.era['harvest'].end}")
    print(f"threshold ladder            {list(cfg.preregistered.threshold_ladder)}")

    h("the archive, as listed")
    print(f"files in the whole archive  {len(idx)}")
    print(f"archive span                {idx['t_obs'].min().date()} .. {idx['t_obs'].max().date()}")
    hv = index.select_window(idx, cfg.era['harvest'].start, cfg.era['harvest'].end)
    print(f"files in harvest window     {len(hv)}")
    print(f"distinct listed sizes       {sorted(set(hv['listed_size']))}")
    print(f"reprocessing batches        "
          f"{pd.to_datetime(hv['last_modified']).dt.to_period('M').value_counts().sort_index().to_dict()}")
    pre2015 = hv[hv['t_obs'].dt.year < 2015]
    print(f"pre-2015 files, all in one batch?  "
          f"{pd.to_datetime(pre2015['last_modified']).dt.to_period('M').nunique() == 1}"
          f"  ({len(pre2015)} files)")
    print(f"duplicate timestamps, whole archive  {int(idx['t_obs'].duplicated().sum())}")

    h("the mirror and the cube")
    print(f"frames ingested             {len(man)}")
    print(f"bytes on disk               {man['bytes'].sum() / 1e9:.2f} GB")
    print(f"every file exactly expected size?  "
          f"{bool((man['bytes'] == cfg.harvest['expected_bytes']).all())}")
    print(f"sha256 recorded for         {int((man['sha256'].astype(str) != '').sum())} frames")
    print(f"cube dims                   {dict(ds.sizes)}")
    print(f"cube variables              {sorted(ds.data_vars)}")
    print(f"cube on disk                "
          f"{sum(f.stat().st_size for f in cube.rglob('*') if f.is_file()) / 1e9:.2f} GB")
    print(f"frame_index == row order?   "
          f"{bool((man['frame_index'].to_numpy() == np.arange(len(man))).all())}")
    print(f"t_obs monotonic, no dups?   "
          f"{bool(man['t_obs'].is_monotonic_increasing and not man['t_obs'].duplicated().any())}")
    tm = pd.to_datetime(ds['time'].values)
    print(f"cube time == manifest t_obs?  "
          f"{bool((tm == pd.to_datetime(man['t_obs']).dt.tz_localize(None)).all())}")

    h("era composition")
    print(man["era"].value_counts().reindex(
        ["ramp_in", "science", "two_observer", "unassigned"]).to_string())

    h("the science window")
    print(f"frames                      {len(sci)}")
    print(f"span                        {sci['t_obs'].min()} .. {sci['t_obs'].max()}")
    days = (sci['t_obs'].max() - sci['t_obs'].min()).days
    print(f"span, days / rotations      {days} / {days / 27.2753:.1f}")
    print(f"longitude gap  max / median / mean  "
          f"{100 * sci['lon_gap_frac'].max():.3f}% / "
          f"{100 * sci['lon_gap_frac'].median():.3f}% / "
          f"{100 * sci['lon_gap_frac'].mean():.3f}%")
    print(f"frames with ANY longitude gap  {int((sci['lon_gap_frac'] > 0).sum())}")
    print(f"NaN fraction, native, median   {100 * sci['nan_frac'].median():.3f}%")
    print(f"coverage fraction, median      {sci['coverage_frac'].median():.5f}")

    h("hazard H2: the quiet-Sun drift, measured on every frame")
    for era in ("ramp_in", "science", "two_observer"):
        e = man[man["era"] == era]
        if len(e):
            print(f"{era:<13} n={len(e):<5} first20 {e['quiet_sun'].iloc[:20].median():7.1f} "
                  f"last20 {e['quiet_sun'].iloc[-20:].median():7.1f} DN/s  "
                  f"min {e['quiet_sun'].min():7.1f}  max {e['quiet_sun'].max():7.1f}")
    f20, l20 = sci['quiet_sun'].iloc[:20].median(), sci['quiet_sun'].iloc[-20:].median()
    print(f"science era change          {f20:.1f} -> {l20:.1f} DN/s "
          f"({100 * (l20 - f20) / f20:+.1f}%)")
    print(f"p99, science first20/last20 {sci['p99'].iloc[:20].median():.0f} -> "
          f"{sci['p99'].iloc[-20:].median():.0f} DN/s")
    r = (man['quiet_sun'] / man['quiet_sun_native'])
    print(f"working/native quiet-Sun    mean {r.mean():.5f}  "
          f"min {r.min():.5f}  max {r.max():.5f}")
    thr = cfg.preregistered.threshold_ladder[1]
    print(f"a FIXED {thr}x threshold set on frame 0 would, by the last science "
          f"frame, sit at {thr * f20 / l20:.2f}x that frame's own quiet Sun")

    h("the observing record")
    print(f"nominal slots in harvest    {len(slots)}")
    print(f"slots filled                {int(slots['present'].sum())} "
          f"({100 * slots['present'].mean():.1f}%)")
    per_day = slots.assign(d=pd.to_datetime(slots['slot']).dt.tz_convert(None).dt.date) \
                   .groupby('d')['present'].sum()
    print(f"days with 2 / 1 / 0 frames  {int((per_day == 2).sum())} / "
          f"{int((per_day == 1).sum())} / {int((per_day == 0).sum())}")
    gaps = cadence.gap_runs(slots)
    print(f"gaps longer than a day      {len(gaps)}")
    print("longest five:")
    for _, g in gaps.head(5).iterrows():
        print(f"    {pd.Timestamp(g['start']).date()} .. {pd.Timestamp(g['end']).date()}"
              f"  {g['days']:>6.0f} d  ({int(g['n_slots'])} slots)")
    ssl = slots[slots["era"] == "science"]
    print(f"science era slots filled    {int(ssl['present'].sum())} of {len(ssl)} "
          f"({100 * ssl['present'].mean():.1f}%)")
    print(f"offset from nominal slot    median {slots['offset_min'].median():.2f} min, "
          f"max {slots['offset_min'].abs().max():.2f} min")

    h("QC flags")
    counts = pd.Series([f for fl in man["qc_flags"] for f in fl]).value_counts()
    from stereo_butterflai.io import naming
    for flag in naming.QC_FLAGS:
        n = int(counts.get(flag, 0))
        print(f"    {flag:<22} {n:>6}" + ("   (never fired)" if n == 0 else ""))
    print(f"WCS still known-bad on all frames?  {bool(man['wcs_is_known_bad'].all())}  (D1)")
    print(f"any frame carrying DATE-OBS?        {bool(man['has_date_obs'].any())}  (D2)")
    print(f"distinct header DATE values         {sorted(set(man['header_date']))}  (D3)")
    minute = pd.to_datetime(man['t_obs']).dt.minute.value_counts().sort_index()
    print(f"compositing-minute families         {minute.to_dict()}")

    h("D14 / D15: the frames that lose an observer for one half-day")
    bad = man[man["lon_gap_frac"] > 0]
    bad = bad[bad["era"] == "science"]
    for _, r in bad.sort_values("t_obs").iterrows():
        wedge = float(r["low_signal_wedge_deg"])
        kind = (f"D15, near-zero, wedge {wedge:.1f} deg" if wedge > 0
                else "D14, NaN")
        print(f"    {pd.Timestamp(r['t_obs']):%Y-%m-%d %H:%M}  "
              f"gap {100*r['lon_gap_frac']:5.1f}%  "
              f"NaN {100*r['nan_frac']:6.3f}%  "
              f"sub-floor {100*r['low_signal_frac']:6.3f}%  "
              f"quiet Sun {r['quiet_sun']:6.1f}   {kind}")
    print(f"low_signal_floor                    "
          f"{cfg.preregistered.low_signal_floor} DN/s")
    print(f"frames flagged low_signal_wedge     "
          f"{int(man['qc_flags'].apply(lambda f: 'low_signal_wedge' in f).sum())}")
    print(f"frames with ANY sub-floor pixel     "
          f"{int((man['low_signal_frac'] > 0).sum())} (native grid, |lat|<=60)")
    print(f"healthy frames: lowest in-band pixel"
          f"  -- see pipelines/verify_w1.py, 21.6 DN/s over 2921 frames")
    print(f"science frames with a longitude gap {len(bad)} of "
          f"{int((man['era'] == 'science').sum())}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
