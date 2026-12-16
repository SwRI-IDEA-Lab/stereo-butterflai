#!/usr/bin/env python
"""W4 stage 4: near-side recall against KMAS.  RECALL ONLY, AND IT SELECTS NOTHING.

KMAS sunspot groups are regions that were definitely there, so asking whether
the detector found them has a right answer.  The converse does not: an EUV
304 A detection with no sunspot group is spotless plage, **not** a false
positive, so this stage computes no precision number and none may be derived
from its outputs.  The EUV-to-sunspot ratio is printed beside the published
2-5x so the excess reads as the known behaviour of EUV catalogues (SPoCA 190
EUV vs 37 NOAA; 51% of 6063 SMARP regions carry no NOAA number) rather than
as an error rate.  That misreading is the most inviting wrong conclusion in
W4, which is why hard rule 8 exists.

**It cannot move the operating point** (decision D4).  The primary cell was
pre-registered by gate margin before any recall number existed.  Low recall
is a measured property for W9's selection function to carry, not grounds to
re-pick a cell on a near-side statistic.  This stage reads the CUBE, not the
catalogue, so it has no way to feed back into one.

**Containment against the label map, not a bounding box.**  The pre-registered
rule is "does the group fall inside the object's footprint" (OUTLINE 6(a)); a
box is not a footprint, and using one would inflate recall by exactly the
amount an object is not rectangular.  So each frame is re-detected and the
group's pixel tested against the label array -- which also makes this an
independent recomputation of stage 2's objects.

**Recall against emission angle to the WINNING observer**, never against
distance from the sub-Earth point.  The near side rotates in Carrington
longitude at exactly the Carrington rate -- hazard H1's period -- so recall
against longitude is confounded by construction.  Both are written so figure
h08 can show the confound instead of describing it.

**Recall is a property of ONE detector, and does not transfer.**  The
promoted adaptive detector is stricter than the baseline, so its completeness
is a different curve and must be measured, not inherited: ``--detector
adaptive`` re-runs the whole benchmark against the promoted ladder, writing
beside the baseline's table rather than over it.  W9 may not pair one
catalogue's completeness with the other's objects.  Running it does not make
KMAS a selector -- decision D4 is unchanged, this stage still reads the cube,
and the promoted primary was fixed by stage 5's gate before any recall number
for it existed.

Resumable per frame.

    python pipelines/benchmark_kmas.py --detach
    python pipelines/benchmark_kmas.py --status
    python pipelines/benchmark_kmas.py --detector adaptive --detach
"""

from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai import grid                                         # noqa: E402
from stereo_butterflai.config import load_config                           # noqa: E402
from stereo_butterflai.crosslink import benchmark, kmas_reference as kr    # noqa: E402
from stereo_butterflai.detect import adaptive, baseline, qc                # noqa: E402
from stereo_butterflai.harvest import runner                               # noqa: E402
from stereo_butterflai.io import store, tables                             # noqa: E402
from stereo_butterflai.photometry import condition                         # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402
from stereo_butterflai.runstate import append_ledger, read_ledger          # noqa: E402

from _w3_common import cube_path, geometry_cube_path, science_frames       # noqa: E402
from _w4_common import (PREFIX, catalog_dir, cells_for,                   # noqa: E402
                        condq_cube_path, detect_dir, is_licensed_for,
                        kmas_csv_path, primary_for, work_hash_for)
from condition_cube import observer_wide, states_of                        # noqa: E402

STAGE = "benchmark_kmas"


def tag_of(detector: str) -> str:
    """The baseline's filenames are UNCHANGED, so its products stay addressable."""
    return "" if detector == "baseline" else f"{detector}_"


def ledger_path(split: str, detector: str = "baseline") -> Path:
    return detect_dir() / f".kmas_{tag_of(detector)}{split}_done.jsonl"


def shard_path(split: str, i: int, detector: str = "baseline") -> Path:
    d = detect_dir() / "kmas_shards"
    d.mkdir(parents=True, exist_ok=True)
    return d / f"kmas_{tag_of(detector)}{split}_{i:05d}.parquet"


def benchmark_one_frame(contrast: np.ndarray, mu: np.ndarray,
                        winner: np.ndarray, groups: pd.DataFrame,
                        cells, detector: str = "baseline",
                        band: float = 60.0) -> pd.DataFrame:
    """Every cell's recall verdict for the groups assigned to one frame."""
    lon = groups["lon"].to_numpy(dtype=float)
    lat = groups["lat"].to_numpy(dtype=float)
    gi, gj = grid.lat_index(lat), grid.lon_index(lon)

    # The geometry each group was seen under, from OUR ephemeris (hard rule
    # 11), never from KMAS's own unsettled `dist_center`.
    mu_win = mu[gi, gj]
    win = winner[gi, gj]

    rows = []
    for rung, floor in cells:
        # The SAME branch as detect_frames.py, so the objects this stage tests
        # containment against are the ones that detector actually writes.
        if detector == "baseline":
            labels, areas = baseline.detect(contrast, float(rung),
                                            float(floor), reference=None)
        else:
            labels, areas, _ = adaptive.detect_adaptive(
                contrast, float(rung), float(floor), lat_limit=band)
        recovered, lab = benchmark.recover(labels, lon, lat)
        area = np.where(lab > 0,
                        np.take(np.r_[0.0, np.asarray(areas, dtype=float)],
                                np.clip(lab, 0, len(areas))),
                        np.nan)
        # Multiplicity is recorded, not collapsed: one EUV object containing
        # several sunspot groups is a measurement in its own right (OUTLINE
        # section 6), and averaging it away would lose it.
        mult = pd.Series(lab).map(pd.Series(lab[lab > 0]).value_counts()
                                  ).fillna(0).to_numpy()
        rows.append(pd.DataFrame({
            "group_id": groups["group_id"].to_numpy(),
            "lon": lon, "lat": lat,
            "area_corr": groups["area_corr"].to_numpy(),
            "dt_hours": groups["dt_hours"].to_numpy(),
            "mu_to_winner": mu_win, "winner": win,
            "rung": float(rung), "min_area_deg2": float(floor),
            "licensed": bool(is_licensed_for(detector, rung, floor)),
            "recovered": recovered,
            "object_area_deg2": area,
            "groups_in_object": mult.astype(int),
        }))
    return pd.concat(rows, ignore_index=True)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--split", default="parity", choices=("parity", "all"))
    ap.add_argument("--detector", default="baseline",
                    choices=("baseline", "adaptive"))
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()

    stage = f"{STAGE}_{tag_of(a.detector)}{a.split}"
    if a.status:
        return runner.print_status(stage)
    if a.detach and not runner.is_detached_child():
        runner.detach(stage, prefix=PREFIX,
                      status_cmd=f"python pipelines/benchmark_kmas.py "
                                 f"--split {a.split} "
                                 f"--detector {a.detector} --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    cfg = load_config()
    whash = work_hash_for(a.detector)
    cells = cells_for(a.detector)
    prim_cell = primary_for(a.detector)
    pkey = (float(prim_cell["rung"]), float(prim_cell["min_area_deg2"]))
    band = float(cfg.preregistered.detection["upgrade"]["stat_band_deg"])
    rule = cfg.preregistered.detection["kmas"]

    print("W4 stage 4: near-side RECALL against KMAS -- it selects nothing")
    print(f"  split        {a.split}")
    print(f"  detector     {a.detector}"
          + ("" if a.detector == "baseline"
             else f" (mu + k*sigma over |lat| <= {band:.0f} deg)"))
    print(f"  primary cell {pkey[0]} / {pkey[1]} deg2")
    print(f"  work hash    {whash[:16]}")
    print(f"  match rule   {rule['match_rule']}, +/-{rule['match_window_h']} h, "
          f"conditioned on {rule['condition_on']}, may_select="
          f"{rule['may_select']}")

    csv = kmas_csv_path()
    sci = science_frames()
    kmas = kr.load(csv, t_start=sci.t_obs.min(), t_end=sci.t_obs.max())
    stats = kr.describe(kmas)
    print(f"  reference    {csv}")
    print(f"               sha256 {kr.sha256(csv)[:16]}")
    print(f"               {stats['group_days']} group-days, "
          f"{stats['unique_groups']} groups, {stats['distinct_days']} days "
          f"over the frame span")
    print(f"               {stats['mean_groups_per_day']:.2f} groups/day mean, "
          f"{stats['median_groups_per_day']:.0f} median, "
          f"{stats['max_groups_per_day']} max; lat "
          f"{stats['lat_min']:.1f} .. {stats['lat_max']:.1f}")

    assigned = benchmark.assign_to_frames(
        kmas, sci, window_h=float(rule["match_window_h"]))
    dropped = assigned.attrs.get("unbenchmarkable_group_days", 0)
    print(f"  assigned     {len(assigned)} group-days to their nearest frame; "
          f"{dropped} outside every window (a coverage property, not a miss)")

    cube = store.open_cube(condq_cube_path(a.split))
    rawc = store.open_cube(cube_path())
    geom = store.open_cube(geometry_cube_path())
    wide = observer_wide()

    by_frame = dict(list(assigned.groupby("frame_row")))
    frames = sorted(by_frame)
    if a.limit:
        frames = frames[:a.limit]

    ledger = ledger_path(a.split, a.detector)
    done = read_ledger(ledger, whash)
    todo = [f for f in frames if str(f) not in done]
    print(f"  {len(frames)} frames carry groups, {len(done)} already done, "
          f"{len(todo)} to do", flush=True)

    if todo:
        with runner.Runner(stage, total=len(todo), prefix=PREFIX) as run:
            for k, fr in enumerate(todo):
                if run.stopping:
                    break
                r = sci.loc[fr]
                i = int(r.frame_index)
                try:
                    c = cube.contrast.isel(time=i).values.astype("float64")
                    if bool(r.one_observer):
                        frame = rawc.euv304.isel(time=i).values
                        row = wide[wide.t_obs == r.t_obs]
                        st = states_of(row.iloc[0])
                        mu, win, info = condition.frame_geometry(
                            st, frame, one_observer=True,
                            rule=cfg.preregistered.winner_rule)
                        c, _ = qc.apply_wedge(c, qc.wedge_mask(
                            st, missing=info["missing"],
                            cutoff_deg=info["cutoff_deg"]))
                    else:
                        mu = geom.mu.isel(time=i).values
                        win = geom.winner.isel(time=i).values

                    out = benchmark_one_frame(c, mu, win,
                                              by_frame[fr], cells,
                                              detector=a.detector,
                                              band=band)
                    out.insert(0, "frame_index", i)
                    out.insert(1, "t_obs", r.t_obs)
                    sp = shard_path(a.split, i, a.detector)
                    tables.write_table(out, sp)
                    sha = hashlib.sha256(sp.read_bytes()).hexdigest()
                except Exception as exc:                        # noqa: BLE001
                    run.log(f"  frame {i} FAILED: {exc}")
                    append_ledger(ledger, {"ok": False, "path": str(fr),
                                           "frame_index": i, "error": str(exc),
                                           "work_hash": whash})
                    run.progress(failed=1)
                    continue

                prim = out[(out.rung == pkey[0])
                           & (out.min_area_deg2 == pkey[1])]
                append_ledger(ledger, {
                    "ok": True, "path": str(fr), "frame_index": i,
                    "t_obs": r.t_obs.isoformat(), "shard": sp.name,
                    "sha256": sha, "n_groups": int(len(by_frame[fr])),
                    "n_recovered_primary": int(prim.recovered.sum()),
                    "work_hash": whash})
                run.progress(done=1)
                if k % 200 == 0:
                    run.log(f"  frame {i}  {len(by_frame[fr])} groups, "
                            f"{int(prim.recovered.sum())} recovered at the "
                            f"primary cell")

    rows = pd.DataFrame(list(read_ledger(ledger, whash).values()))
    if not len(rows):
        print("\nnothing done")
        return 1

    shards = sorted((detect_dir() / "kmas_shards").glob(
        f"kmas_{tag_of(a.detector)}{a.split}_*.parquet"))
    keep = {r["shard"] for _, r in rows.iterrows()}
    tab = pd.concat([tables.read_table(s) for s in shards if s.name in keep],
                    ignore_index=True)

    out_path = (catalog_dir()
                / f"kmas_benchmark_{tag_of(a.detector)}{a.split}.parquet")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tables.write_table(tab, out_path)

    print(f"\n{len(rows)} frames benchmarked -> {out_path}")
    print(f"  {len(tab)} (group-day, cell) verdicts\n")

    print("  recall by cell  --  RECALL ONLY; no precision number exists here")
    print("  cell                 n      recovered   recall")
    for (rung, floor), g in tab.groupby(["rung", "min_area_deg2"]):
        flag = ("" if is_licensed_for(a.detector, rung, floor)
                else "   (NOT licensed)")
        print(f"  {rung}x / {floor:4.0f} deg2   {len(g):6d}   {int(g.recovered.sum()):8d}   "
              f"{g.recovered.mean():.4f}{flag}")

    prim = tab[(tab.rung == pkey[0]) & (tab.min_area_deg2 == pkey[1])]
    print("\n  primary cell, recall against emission angle to the WINNING "
          "observer")
    summ = benchmark.summarise(prim, by="mu_to_winner",
                               bins=np.array([0.0, 0.2, 0.4, 0.6, 0.8, 1.0]))
    for _, s in summ.iterrows():
        if s["n"]:
            print(f"    mu in {str(s['bin']):16s} n={int(s['n']):5d}  "
                  f"recall {s['recall']:.4f} +/- {s['recall_err']:.4f}")

    mult = prim.loc[prim.recovered, "groups_in_object"]
    if len(mult):
        print(f"\n  multiplicity: {float((mult > 1).mean()):.4f} of recovered "
              f"groups share their EUV object with another group "
              f"(max {int(mult.max())})")

    write_manifest(catalog_dir()
                   / f"kmas_benchmark_{tag_of(a.detector)}{a.split}"
                     f".manifest.json",
                   build_manifest(
                       step="W4",
                       inputs=[condq_cube_path(a.split), csv],
                       outputs=[out_path],
                       params={"stage": stage, "work_hash": whash,
                              "detector": a.detector,
                              "primary_cell": list(pkey),
                              "kmas_sha256": kr.sha256(csv),
                              "kmas_reference_stats": stats,
                              "match_rule": rule,
                              "n_frames": int(len(rows)),
                              "n_verdicts": int(len(tab)),
                              "unbenchmarkable_group_days": int(dropped),
                              "note": "RECALL ONLY.  An EUV detection with no "
                                      "KMAS group is spotless plage, not a "
                                      "false positive; no precision number is "
                                      "computed here or derivable from this "
                                      "table.  This benchmark selects nothing "
                                      "(hard rule 8, decision D4).  Recall is "
                                      "a property of THIS detector and does "
                                      "not transfer to another."}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
