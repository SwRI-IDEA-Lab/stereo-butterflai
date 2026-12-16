#!/usr/bin/env python
"""W5 stage 6: is the lineage any good, and is a blended region one or two?

FOUR MEASUREMENTS, kept separate because they are not the same kind of claim.

**1. Scored against designed truth.**  The synthetic fixture carries a
deliberate merge (frames 3->4), a deliberate split (5->6), a birth and a
death, plus a seam-straddling region and the m = 3 and H2 hazards.  AOGM/TRA
is the Cell Tracking Challenge measure -- the only published tracking metric
that scores SPLIT errors, which is the error this project is most exposed to
(hazard H3).  It is the only place a lineage can be scored against an answer
somebody wrote down.

**2. Time-reversal invariance, on the real data.**  Mutual maximum overlap is
symmetric, so tracking the series backwards must return the identical edge
set.  Gap closing is the asymmetric part -- it looks ahead from unmatched
parents -- so any disagreement should live there, and is reported split out
rather than averaged away.  No ground truth is needed for this, which is the
point.

**3. Cadence dependence.**  Track on every other frame and see how much
shatters.  A longer cadence SHOULD lose the shortest tracks; what would be
alarming is the long ones breaking.  Reported as ratios with the expected
direction stated, not scored against a threshold nobody registered.

**4. THE FRAGMENTATION QUESTION, answered.**  ``docs/notes/fragmentation.md``
parked it for W5 in these words: *"Does a blended region track as one object?
If an envelope holding two sunspot groups is stable across a disc passage, it
is one EUV region with a complicated interior and the catalogue is right as it
stands.  If it repeatedly splits and re-merges frame to frame, the single
label is hiding two objects."*  Its addendum adds the cheaper test: do the two
groups sharing one BASELINE object fall in two separately-tracking regions in
the PROMOTED catalogue?

Both are measured here.  **Neither selects anything** (hard rule 8, decision
D4): no cell moves, no detector is chosen, and KMAS is used only to say which
objects are blended -- a statement about groups that were definitely there.
Any lifetime comparison against KMAS carries defect D6, which corrupts KMAS
lifetimes specifically (``group_id`` reused across physically distinct
groups), so lifetimes are NOT compared.

    python pipelines/score_lineage.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai import grid                                         # noqa: E402
from stereo_butterflai.detect import baseline                              # noqa: E402
from stereo_butterflai.io import store, tables                             # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402
from stereo_butterflai.track import lineage, metrics, tracks as T          # noqa: E402

from _w3_common import science_frames                                      # noqa: E402
from _w4_common import catalog_dir, promoted_primary_cell                  # noqa: E402
from _w5_common import (blending_path, cells_for_cube, label_cube_path,    # noqa: E402
                        primary_track_set, scores_path, set_tag, track_dir,
                        tracker, work_hash_track)
from build_tracks import l0_per_position                                   # noqa: E402
from track_objects import shard_dir                                        # noqa: E402


def score_fixture(trkr: dict) -> dict:
    """AOGM/TRA against the fixture's designed lineage."""
    from make_fixtures import build
    frames, truth, tedges = build()
    labs = [baseline.detect(frames[i], 1.9, 15.0)[0] for i in range(len(frames))]
    fr = pd.DataFrame({
        "frame_index": np.arange(len(frames)),
        "t_obs": pd.date_range("2012-06-01T00:06", periods=len(frames),
                               freq="12h", tz="UTC")})
    e, n = lineage.build_lineage(
        lambda p: labs[p], fr, law=str(trkr["rotation_law"]),
        max_gap_frames=int(trkr["max_gap_frames"]),
        min_fraction=float(trkr["merge_split_min_fraction"]))

    gt_nodes = {(int(r.frame), int(r.gt_id)) for r in truth.itertuples()}
    gt_edges = set()
    for i in range(len(frames) - 1):
        a = {int(r.gt_id) for r in truth[truth.frame == i].itertuples()}
        b = {int(r.gt_id) for r in truth[truth.frame == i + 1].itertuples()}
        for g in a & b:
            gt_edges.add(((i, g), (i + 1, g)))
    for r in tedges.itertuples():
        if r.kind in ("merge", "split"):
            gt_edges.add(((int(r.frame_from), int(r.id_from)),
                          (int(r.frame_to), int(r.id_to))))

    matching = {}
    for r in truth.itertuples():
        lab = int(metrics.match_by_containment(labs[int(r.frame)], r.lon, r.lat))
        if lab:
            matching[(int(r.frame), int(r.gt_id))] = (int(r.frame), lab)

    comp_nodes = {(int(x.pos), int(x.label)) for x in n.itertuples()}
    comp_edges = {((int(x.pos_from), int(x.label_from)),
                   (int(x.pos_to), int(x.label_to))) for x in e.itertuples()}
    res = metrics.aogm(gt_nodes, gt_edges, comp_nodes, comp_edges, matching)

    rev = metrics.reverse_agreement(
        e,
        lineage.build_lineage(
            lambda p: labs[::-1][p], fr, law=str(trkr["rotation_law"]),
            max_gap_frames=int(trkr["max_gap_frames"]),
            min_fraction=float(trkr["merge_split_min_fraction"]))[0],
        len(frames))
    return {**res, **{f"rev_{k}": v for k, v in rev.items()}}


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--skip-blending", action="store_true")
    a = ap.parse_args()

    trkr = tracker()
    whash = work_hash_track()
    ts = primary_track_set()
    pol = str(trkr["identity_policy"])
    frames = science_frames().reset_index(drop=True)[["frame_index", "t_obs"]]
    l0 = l0_per_position(frames)

    print("W5 stage 6: scoring the lineage")
    print(f"  work hash  {whash[:16]}")

    # ---- 1. the known answer -------------------------------------------
    fx = score_fixture(trkr)
    print("\n  1. the synthetic fixture, which has a DESIGNED merge and split")
    print(f"     TRA {fx['tra']:.4f}   AOGM {fx['aogm']:.1f} of "
          f"{fx['aogm0']:.1f}")
    print(f"     false negatives {fx['fn']}, false positives {fx['fp']}, "
          f"node splits {fx['ns']}, edges added {fx['ea']}, deleted {fx['ed']}")
    print(f"     time-reversal on the fixture: Jaccard "
          f"{fx['rev_jaccard']:.4f}")

    # ---- 2. time reversal on the real series ----------------------------
    nodes = pd.read_parquet(shard_dir() / f"nodes_{set_tag(ts)}.parquet")
    edges = pd.read_parquet(shard_dir() / f"edges_{set_tag(ts)}.parquet")
    cells = cells_for_cube(ts["detector"])
    ci = cells.index((ts["rung"], ts["min_area_deg2"]))
    ds = store.open_cube(label_cube_path(ts["detector"], ts["eps_split"]))
    arr = ds["labels"]
    npos = len(frames)

    print("\n  2. time reversal on the real series "
          "(mutual max overlap is symmetric)")
    rev_edges, _ = lineage.build_lineage(
        lambda p: arr.isel(time=npos - 1 - p, cell=ci).values, frames,
        law=ts["rotation_law"], max_gap_frames=int(ts["max_gap_frames"]),
        min_fraction=float(trkr["merge_split_min_fraction"]))
    rev = metrics.reverse_agreement(edges, rev_edges, npos)
    print(f"     forward {rev['n_forward']}, reverse {rev['n_reverse']}, "
          f"agree {rev['n_agree']}  (Jaccard {rev['jaccard']:.5f})")
    g_only = edges.loc[edges['gap_frames'] > 0]
    print(f"     of the {rev['n_only_forward']} forward-only edges, the "
          f"forward run has {len(g_only)} gap edges in total")

    # ---- 3. cadence decimation ------------------------------------------
    print("\n  3. cadence: the same tracker on every other frame (24 h)")
    dec_pos = list(range(0, npos, 2))
    dec_frames = frames.iloc[dec_pos].reset_index(drop=True)
    dec_e, dec_n = lineage.build_lineage(
        lambda p: arr.isel(time=dec_pos[p], cell=ci).values, dec_frames,
        law=ts["rotation_law"], max_gap_frames=int(ts["max_gap_frames"]),
        min_fraction=float(trkr["merge_split_min_fraction"]))
    full_tracks = T.summarise(T.assign_tracks(nodes, edges, pol), edges,
                              policy=pol, frames=frames, l0_deg=l0)
    dec_tracks = T.summarise(T.assign_tracks(dec_n, dec_e, pol), dec_e,
                             policy=pol, frames=dec_frames,
                             l0_deg=l0[dec_pos])
    frag = metrics.fragmentation(full_tracks, dec_tracks)
    print(f"     tracks {frag['n_tracks_full']} -> "
          f"{frag['n_tracks_decimated']}  "
          f"(ratio {frag['track_count_ratio']:.3f})")
    print(f"     median lifetime {frag['median_lifetime_full_d']:.2f} d -> "
          f"{frag['median_lifetime_decimated_d']:.2f} d")

    # TIDY, not wide.  Three dicts with different keys unioned into three
    # rows would be mostly NaN, and every reader would have to know which
    # key belongs to which row.  One row per measurement, with the group it
    # came from, is what the report and the figure both read.
    scores = pd.DataFrame(
        [{"group": g, "metric": k, "value": float(v)}
         for g, d in (("fixture", fx), ("real_time_reversal", rev),
                      ("real_decimation", frag))
         for k, v in d.items() if isinstance(v, (int, float, bool))])
    # The three headline numbers the report quotes, under stable names, so
    # renaming a key inside metrics.py cannot silently empty a panel.
    scores = pd.concat([scores, pd.DataFrame([
        {"group": "headline", "metric": "fixture_tra",
         "value": float(fx["tra"])},
        {"group": "headline", "metric": "reversal_jaccard",
         "value": float(rev["jaccard"])},
        {"group": "headline", "metric": "decimation_fragmentation",
         "value": float(frag["track_count_ratio"])},
    ])], ignore_index=True)
    tables.write_table(scores, scores_path())

    # ---- 4. the fragmentation question ----------------------------------
    if not a.skip_blending:
        blend = answer_fragmentation(ts, nodes, edges, pol, frames, l0, arr, ci)
        if blend is not None:
            tables.write_table(blend, blending_path())

    write_manifest(track_dir() / "scores.manifest.json", build_manifest(
        step="W5", inputs=[shard_dir()],
        outputs=[scores_path(), blending_path()],
        params={"track_section_hash": whash, "track_set": set_tag(ts),
                "tra_fixture": float(fx["tra"]),
                "reverse_jaccard": float(rev["jaccard"]),
                "note": "KMAS is used ONLY to say which objects are blended. "
                        "It selects nothing (hard rule 8, decision D4), and "
                        "no lifetime is compared against it: defect D6 "
                        "corrupts KMAS lifetimes specifically."}))
    return 0


def answer_fragmentation(ts, nodes, edges, pol, frames, l0, arr, ci):
    """Is a blended envelope one region or two?  Two independent readings."""
    bench = catalog_dir() / "kmas_benchmark_parity.parquet"
    if not bench.exists():
        print("\n  4. fragmentation: W4's KMAS benchmark is not on disk; "
              "skipped")
        return None
    print("\n  4. THE FRAGMENTATION QUESTION "
          "(docs/notes/fragmentation.md), answered")

    k = pd.read_parquet(bench)
    k = k[(k["rung"] == ts["rung"])
          & (k["min_area_deg2"] == ts["min_area_deg2"])
          & k["recovered"]].copy()
    pos_of = {int(f): i for i, f in enumerate(frames["frame_index"])}
    k["pos"] = k["frame_index"].map(pos_of)
    k = k.dropna(subset=["pos"])
    k["pos"] = k["pos"].astype(int)

    # Which baseline label each recovered group sits in, by CONTAINMENT.
    labs = {}
    for p in sorted(k["pos"].unique()):
        labs[p] = arr.isel(time=int(p), cell=ci).values
    k["label"] = [int(metrics.match_by_containment(labs[p], lo, la))
                  for p, lo, la in zip(k["pos"], k["lon"], k["lat"])]
    k = k[k["label"] > 0]

    full = T.assign_tracks(nodes, edges, pol)
    key = full.set_index(["pos", "label"])["track_id"]
    k["track_id"] = [key.get((p, l), -1)
                     for p, l in zip(k["pos"], k["label"])]
    k = k[k["track_id"] >= 0]

    # READING A -- in TRACK space, with no second catalogue: does a blended
    # envelope keep splitting and re-merging, or is it stable?
    blended = k["groups_in_object"] >= 2
    ev = full.groupby("track_id")[["in_merge", "in_split"]].mean()
    n_nodes = full.groupby("track_id").size()
    k["frac_nodes_in_merge"] = k["track_id"].map(ev["in_merge"])
    k["frac_nodes_in_split"] = k["track_id"].map(ev["in_split"])
    k["track_n_nodes"] = k["track_id"].map(n_nodes)
    for name, sel in (("blended (>=2 groups)", blended),
                      ("single-group", ~blended)):
        g = k[sel]
        print(f"     {name:22s} n={len(g):6d}  "
              f"nodes in a merge {g.frac_nodes_in_merge.mean():.3f}  "
              f"in a split {g.frac_nodes_in_split.mean():.3f}  "
              f"track length {g.track_n_nodes.median():.0f}")

    # READING B -- the addendum's test: do the groups sharing one BASELINE
    # object fall in two separately-tracking regions in the PROMOTED one?
    pp = promoted_primary_cell()
    apath = label_cube_path("adaptive", ts["eps_split"])
    atag = None
    if apath.exists():
        acells = cells_for_cube("adaptive")
        aci = acells.index((pp["rung"], pp["min_area_deg2"]))
        ads = store.open_cube(apath)["labels"]
        from _w5_common import track_sets
        for t in track_sets():
            if (t["detector"] == "adaptive" and t["rung"] == pp["rung"]
                    and t["min_area_deg2"] == pp["min_area_deg2"]):
                atag = set_tag(t)
                break
    if atag is None or not (shard_dir() / f"nodes_{atag}.parquet").exists():
        print("     the promoted detector's tracks are not on disk; "
              "reading B skipped")
        return k

    an = pd.read_parquet(shard_dir() / f"nodes_{atag}.parquet")
    ae = pd.read_parquet(shard_dir() / f"edges_{atag}.parquet")
    afull = T.assign_tracks(an, ae, pol)
    akey = afull.set_index(["pos", "label"])["track_id"]
    alabs = {p: ads.isel(time=int(p), cell=aci).values
             for p in sorted(k["pos"].unique())}
    k["adaptive_label"] = [int(metrics.match_by_containment(alabs[p], lo, la))
                           for p, lo, la in zip(k["pos"], k["lon"], k["lat"])]
    k["adaptive_track"] = [akey.get((p, l), -1) if l > 0 else -1
                           for p, l in zip(k["pos"], k["adaptive_label"])]

    shared = k[k["groups_in_object"] >= 2]
    g = shared.groupby(["pos", "label"])
    split_counts = g["adaptive_track"].apply(
        lambda s: s[s >= 0].nunique())
    found = g["adaptive_track"].apply(lambda s: (s >= 0).sum())
    ok = split_counts[found >= 2]
    print(f"     blended baseline objects with >=2 groups still found by the")
    print(f"     promoted detector: {len(ok)}")
    if len(ok):
        print(f"       {100 * (ok >= 2).mean():.1f}% resolve into two or more "
              f"SEPARATE promoted tracks")
        print(f"       {100 * (ok == 1).mean():.1f}% remain one promoted track")
    return k


if __name__ == "__main__":
    raise SystemExit(main())
