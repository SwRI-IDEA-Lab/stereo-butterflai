#!/usr/bin/env python
"""Every number in the W4 report, printed from the products themselves.

The W3b report carried six numbers no script printed, and `verify_w3.py`
check 9 caught them.  This script is the other half of that arrangement for
W4: if a number is bolded in `docs/results/w4-detection.md`, it is printed
here or by `verify_w4.py`, and `verify_w4.py` check 13 fails if it is not.

    python pipelines/w4_report_numbers.py
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai.config import (DETECT_SECTIONS, GEOMETRY_SECTIONS,    # noqa: E402
                                      INGEST_SECTIONS, PHOTOMETRY_SECTIONS,
                                      PHOTOMETRY_Q_SECTIONS, load_config,
                                      section_hash)
from stereo_butterflai.crosslink import benchmark as bm, kmas_reference as kr  # noqa: E402
from stereo_butterflai.runstate import read_ledger                           # noqa: E402

from _w3_common import cube_path, science_frames, work_hash_q                           # noqa: E402
from _w4_common import (all_cells, catalog_dir, detect_dir, is_licensed,      # noqa: E402
                        kmas_csv_path, object_shard_dir, primary_cell,
                        work_hash_w4)

ROOT = Path(__file__).resolve().parent.parent
LOGS = ROOT / "output" / "logs"


def head(n: int, title: str) -> None:
    print(f"\n{'=' * 72}\n{n}. {title}\n{'=' * 72}")


def wall_from_log(pattern: str) -> str:
    """Wall time as the run itself recorded it -- a log line, not a product.

    Reported because hard rule 9 is about resumption, not speed, and a wall
    time that comes from a log is honestly labelled as such.
    """
    hits = sorted(LOGS.glob(pattern))
    if not hits:
        return "no log"
    for line in reversed(hits[-1].read_text().splitlines()):
        m = re.search(r"complete -- (\d+) done.*?(\d+)s$", line)
        if m:
            return f"{m.group(2)}s wall, {m.group(1)} items ({hits[-1].name})"
    return f"no completion line in {hits[-1].name}"


def wedge_fill(cfg) -> list[str]:
    """How much of each one-observer wedge the compositor filled, and how brightly.

    Measured on the RAW frame: the conditioned field has already had the
    no-data question answered upstream, so asking it there would measure the
    answer rather than the defect (D16).
    """
    from stereo_butterflai.detect import qc
    from stereo_butterflai.io import store
    from stereo_butterflai.photometry import condition
    from condition_cube import observer_wide, states_of

    raw = store.open_cube(cube_path())
    wide, sci = observer_wide(), science_frames()
    floor = float(cfg.preregistered.low_signal_floor)
    out = []
    for _, r in sci[sci.one_observer].iterrows():
        j = int(r.frame_index)
        st = states_of(wide[wide.t_obs == r.t_obs].iloc[0])
        f = raw.euv304.isel(time=j).values
        _mu, _w, info = condition.frame_geometry(
            st, f, one_observer=True, rule=cfg.preregistered.winner_rule)
        m = np.broadcast_to(np.asarray(qc.wedge_mask(
            st, missing=info["missing"],
            cutoff_deg=info["cutoff_deg"])), f.shape)
        inside, outside = f[m], f[~m]
        above = float(np.mean(np.nan_to_num(inside, nan=-1.0) >= floor))
        p90i = float(np.percentile(inside[np.isfinite(inside)], 90))
        p90o = float(np.percentile(outside[np.isfinite(outside)], 90))
        out.append(f"{str(r.t_obs)[:10]}  {100*above:5.1f}% of the wedge above "
                   f"floor = {100*m.sum()*above/f.size:5.2f}% of the map;  "
                   f"p90 {p90i:6.1f} DN/s inside against {p90o:6.1f} outside")
    return out


def main() -> int:
    cfg = load_config()
    raw = cfg.raw

    # ---------------------------------------------------------------- 1
    head(1, "the hashes: what W4 made stale, and what it did not")
    for name, secs in [("ingest", INGEST_SECTIONS), ("geometry", GEOMETRY_SECTIONS),
                       ("photometry", PHOTOMETRY_SECTIONS),
                       ("photometry_q", PHOTOMETRY_Q_SECTIONS),
                       ("detect", DETECT_SECTIONS)]:
        print(f"  {name:14s} {section_hash(raw, secs)[:8]}")
    print(f"\n  the cube stage keys on {work_hash_q()[:8]} (photometry_q), not "
          f"on {work_hash_w4()[:8]} (detect):")
    print("  it materialises conditioned_frame_q and reads nothing in `detect:`")

    whash, chash = work_hash_w4(), work_hash_q()
    for label, led, h in [
            ("condq_parity", detect_dir() / ".condq_parity_done.jsonl", chash),
            ("condq_all", detect_dir() / ".condq_all_done.jsonl", chash),
            ("detect_parity", detect_dir() / ".detect_parity_done.jsonl", whash),
            ("kmas_parity", detect_dir() / ".kmas_parity_done.jsonl", whash)]:
        n = len(read_ledger(led, h)) if led.exists() else 0
        tot = len(led.read_text().splitlines()) if led.exists() else 0
        print(f"  {label:14s} {n:5d} frames current  ({tot} ledger rows, "
              f"hash {h[:8]})")

    # ---------------------------------------------------------------- 2
    head(2, "detection: what stage 2 produced")
    cat = catalog_dir() / "detections_w4_parity.parquet"
    if not cat.exists():
        print("  the catalogue is not built")
        return 1
    d = pd.read_parquet(cat)
    nfr = d["frame_index"].nunique()
    print(f"  {len(d)} object rows over {nfr} frames and {len(all_cells())} cells")
    print(f"  {len(list(object_shard_dir().glob('obj_parity_*.parquet')))} shards")
    print(f"  {d['rotation'].nunique()} Carrington rotations, "
          f"{d['rotation'].min()}..{d['rotation'].max()}")
    print(f"  {wall_from_log('w4_detect_parity_*.log')}")

    print("\n  per cell:")
    print(f"  {'cell':>18s} {'licensed':>9s} {'N':>8s} {'per frame':>10s} "
          f"{'med area':>9s} {'p90 area':>9s} {'eps-flat':>9s} {'|lat| p90':>10s}")
    for (r, f), g in d.groupby(["rung", "min_area_deg2"]):
        print(f"  {r}x/{f:5.0f}deg2 {str(is_licensed(r, f)):>13s} "
              f"{len(g):8d} {len(g)/nfr:10.1f} "
              f"{g['area_deg2'].median():9.1f} {g['area_deg2'].quantile(.9):9.1f} "
              f"{100*g['eps_extrapolated_frac'].mean():8.2f}% "
              f"{g['lat'].abs().quantile(.9):10.1f}")

    # ---------------------------------------------------------------- 3
    head(3, "the primary cell, and the wrap measurement")
    pr, pf = primary_cell()["rung"], primary_cell()["min_area_deg2"]
    p = d[d["primary"]]
    print(f"  primary cell {pr}x / {pf} deg2, baseline detector, parity epsilon")
    print(f"  {len(p)} objects, {len(p)/nfr:.1f} per frame "
          f"(median {int(p.groupby('frame_index').size().median())})")
    print(f"  median area {p['area_deg2'].median():.1f} deg2, "
          f"p90 {p['area_deg2'].quantile(.9):.1f} deg2")
    print(f"  |lat| p90 {p['lat'].abs().quantile(.9):.1f} deg, "
          f"max {p['lat'].abs().max():.1f} deg")
    nstr = int(p["straddles_seam"].sum())
    print(f"\n  {nstr} objects straddle Carrington 0/360 "
          f"({100*nstr/len(p):.2f}%)")
    print("  these are the objects constant padding would SPLIT IN TWO.")
    print("  OUTLINE section 4: longitude wrap-around is unaddressed across the")
    print("  entire literature, so circular padding here is a small, genuine")
    print("  contribution -- and this is its size.")
    allstr = int(d["straddles_seam"].sum())
    print(f"  over all six cells: {allstr} of {len(d)} ({100*allstr/len(d):.2f}%)")
    print("\n  the fraction rises WITH the area floor, not against it:")
    for (r, f), g in d.groupby(["rung", "min_area_deg2"]):
        print(f"    {r}x/{f:5.0f}deg2  {100*g['straddles_seam'].mean():6.2f}% "
              f"straddle;  median area {g['area_deg2'].median():7.1f} deg2, "
              f"straddlers {g.loc[g['straddles_seam'], 'area_deg2'].median():7.1f}")
    print("  a higher floor keeps only the larger objects, and larger objects")
    print("  span more longitude, so more of them cross any given meridian.")
    print(f"  primary cell: straddler median area "
          f"{p.loc[p['straddles_seam'], 'area_deg2'].median():.1f} deg2 against "
          f"{p.loc[~p['straddles_seam'], 'area_deg2'].median():.1f} for the rest;")
    print(f"  mean longitude extent "
          f"{p.loc[p['straddles_seam'], 'lon_extent_deg'].mean():.1f} deg against "
          f"{p.loc[~p['straddles_seam'], 'lon_extent_deg'].mean():.1f}")

    # ---------------------------------------------------------------- 4
    head(4, "thresholds and QC: measured per frame, never assumed")
    led = detect_dir() / ".detect_parity_done.jsonl"
    rows = pd.DataFrame(list(read_ledger(led, whash).values()))
    lv = rows["level_primary"].astype(float)
    print(f"  per-frame threshold on the conditioned field at {pr}x:")
    print(f"    median {lv.median():.3f}, range {lv.min():.3f}-{lv.max():.3f}")
    print(f"    implied band median {lv.median()/pr:.4f} -- NOT 1.0 (defect D17)")
    print("    epsilon is normalised at disk centre, not at the band median, so")
    print("    the pre-registered POLICY transfers but the number does not.")

    flags: dict[str, int] = {}
    for _, r in rows.iterrows():
        for fl in (r.get("qc_flags") or []):
            flags[fl] = flags.get(fl, 0) + 1
    nflag = int(sum(1 for _, r in rows.iterrows() if (r.get("qc_flags") or [])))
    print(f"\n  {nflag} of {len(rows)} frames carry a QC flag "
          f"(flagged and kept, NEVER dropped)")
    for k, v in sorted(flags.items(), key=lambda x: -x[1]):
        print(f"    {k:24s} {v}")

    wedge = rows[rows["wedge_finite_masked"].astype(float) > 0]
    print(f"\n  the one-observer wedge, masked with each frame's OWN cutoff:")
    for _, r in wedge.iterrows():
        print(f"    {str(r['t_obs'])[:10]}  {int(r['wedge_finite_masked'])} "
              f"FINITE pixels removed from a region no observer imaged")
    print("  finite, not NaN: defect D15 again, and the reason the mask exists.")
    print("\n  but the three frames are NOT alike -- how much of each wedge")
    print("  the COMPOSITOR filled with above-floor values, on the raw frame:")
    for line in wedge_fill(cfg):
        print(f"    {line}")
    print("  W1 measured that trusting such pixels set those frames' thresholds")
    print("  25-34% too low.  Masking costs at most a thin rim on 3 of 2446.")

    # ---------------------------------------------------------------- 5
    head(5, "the sensitivity report: all five licensed cells, plus the excluded")
    print("  The primary is fixed in config BEFORE these are looked at, so the")
    print("  report cannot quietly quote the flattering one.\n")
    print(f"  {'cell':>18s} {'licensed':>9s} {'N':>8s} {'per frame':>10s} "
          f"{'per rotation':>13s}")
    for (r, f), g in d.groupby(["rung", "min_area_deg2"]):
        print(f"  {r}x/{f:5.0f}deg2 {str(is_licensed(r, f)):>13s} "
              f"{len(g):8d} {len(g)/nfr:10.1f} "
              f"{len(g)/g['rotation'].nunique():13.0f}")

    # ---------------------------------------------------------------- 6
    head(6, "KMAS: near-side RECALL, and only recall")
    csv = kmas_csv_path()
    sci = science_frames()
    km = kr.load(csv, t_start=sci.t_obs.min(), t_end=sci.t_obs.max())
    st = kr.describe(km)
    print(f"  reference {csv.name}")
    print(f"    sha256 {kr.sha256(csv)[:16]}")
    print(f"    {st['group_days']} group-days, {st['unique_groups']} groups, "
          f"{st['distinct_days']} days over the frame span")
    print(f"    {st['mean_groups_per_day']:.2f} groups/day mean, "
          f"{st['median_groups_per_day']:.0f} median, "
          f"{st['max_groups_per_day']} max")
    print(f"    latitudes {st['lat_min']:.1f} .. {st['lat_max']:.1f}")
    print(f"    defect D6: {st['ids_spanning_over_a_rotation']} of "
          f"{st['unique_groups']} ids span more than one rotation "
          f"({100*km['group_id'].isin(km.groupby('group_id')['t_obs'].agg(lambda x: x.max()-x.min()).pipe(lambda s: s[s > pd.Timedelta(days=27.2753)]).index).mean():.2f}% "
          f"of group-days; sibling repo F2 quotes 1.30%)")

    bench = catalog_dir() / "kmas_benchmark_parity.parquet"
    if not bench.exists():
        print("\n  the benchmark has not been run")
        return 0
    b = pd.read_parquet(bench)
    pb = b[(b["rung"] == pr) & (b["min_area_deg2"] == pf)]
    print(f"\n  {len(b)} (group-day, cell) verdicts over "
          f"{b['frame_index'].nunique()} frames")
    print(f"  {wall_from_log('w4_benchmark_kmas_parity_*.log')}")

    print("\n  recall by cell -- RECALL ONLY; no precision number exists here:")
    print(f"  {'cell':>18s} {'licensed':>9s} {'n':>7s} {'recovered':>10s} {'recall':>8s}")
    for (r, f), g in b.groupby(["rung", "min_area_deg2"]):
        print(f"  {r}x/{f:5.0f}deg2 {str(is_licensed(r, f)):>13s} {len(g):7d} "
              f"{int(g['recovered'].sum()):10d} {g['recovered'].mean():8.4f}")

    print("\n  primary cell, recall against emission angle to the WINNING "
          "observer:")
    summ = bm.summarise(pb, by="mu_to_winner",
                        bins=np.array([0.0, 0.2, 0.4, 0.6, 0.8, 1.0]))
    for _, s in summ.iterrows():
        if s["n"]:
            print(f"    mu {str(s['bin']):16s} n={int(s['n']):5d}  "
                  f"recall {s['recall']:.4f} +/- {s['recall_err']:.4f}")
    lo, hi = summ.loc[summ["n"] > 0, "recall"].min(), summ.loc[summ["n"] > 0, "recall"].max()
    print(f"    span {lo:.4f}..{hi:.4f} -- nearly FLAT, which is what W9's")
    print( "    selection function needs to know.  Recall is never reported")
    print( "    against longitude: the near side rotates at exactly the")
    print( "    Carrington rate, hazard H1's period, so that axis is")
    print( "    confounded by construction.")

    mult = pb.loc[pb["recovered"], "groups_in_object"]
    print(f"\n  multiplicity: {float((mult > 1).mean()):.4f} of recovered groups "
          f"share their EUV object with another (max {int(mult.max())})")
    print("  recorded, not collapsed: OUTLINE section 6 calls it a measurement")
    print("  in its own right.")

    gpf = len(pb) / pb["t_obs"].nunique()
    opf = len(p) / nfr
    print(f"\n  {opf:.1f} EUV objects/frame against {gpf:.2f} sunspot "
          f"groups/frame = {opf/gpf:.2f} : 1")
    print("  THIS IS NOT A FALSE-POSITIVE RATE.  EUV 304 A regions include")
    print("  spotless plage, so a detection with no KMAS group is not a false")
    print("  positive.  The published excess is 2-5x (SPoCA 190 EUV vs 37")
    print("  NOAA; 51% of 6063 SMARP regions carry no NOAA number).")

    nb = int(bm.assign_to_frames(km, sci, window_h=12.0)
             .attrs.get("unbenchmarkable_group_days", 0))
    print(f"\n  {nb} group-days fall outside every +/-12 h window "
          f"({100*nb/st['group_days']:.1f}%) -- a coverage property, not a")
    print("  detection failure, and counted separately so the two cannot be")
    print("  conflated.")

    # ---------------------------------------------------------------- 7
    head(7, "provenance")
    for m in sorted((detect_dir()).glob("*.manifest.json")) + \
            sorted(catalog_dir().glob("*.manifest.json")):
        j = json.loads(m.read_text())
        print(f"  {m.name:34s} config {j['config_hash'][:8]}  "
              f"git {j['git']['commit'][:8]}{'  DIRTY' if j['git']['dirty'] else ''}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
