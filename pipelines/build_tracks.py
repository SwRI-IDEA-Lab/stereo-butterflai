#!/usr/bin/env python
"""W5 stage 3: tracks -- the lineage graph reduced under an identity policy.

TWO POLICIES, BOTH WRITTEN, because hazard H3 says the policy can decide the
answer.  ``strict`` terminates identity at every merge and split -- the
canonical solar rule (DeForest et al. 2007), and the primary.
``dominant_parent`` carries identity through on the area-weighted largest
parent, with the event flagged.  Each is one predicate over columns already on
disk, so the graph is reduced twice and never re-associated.

NOTHING IS RE-DERIVED HERE.  Stage 2 wrote the measurements; this stage walks
chains and aggregates.  That is what makes the two policies comparable: they
cannot disagree about what overlapped what, only about what the overlap means.

FAR-SIDE TRANSITS COME FROM W2's EPHEMERIS, NEVER FROM THE CLOSED FORM.  A
transit is near -> far -> near **within one track**: the region was
Earth-visible, went round the back, and came back as the same track -- exactly
the event Greenwich, Debrecen and KMAS cannot record, because all three mint a
new identifier for a far-side survivor.  Near-side-ness is
``|lon - L0| <= near_side_half_angle_deg`` with ``L0`` from
``data/geometry/observers.parquet``.  ``grid.L0_closed_form`` carries a ~1.4
deg ANNUAL error (defect D9) and is never used for a longitude the science
depends on.

W5 COUNTS TRANSITS; IT DOES NOT MAKE THE HEADLINE A CLAIM.  That is W10's,
with W9's null underneath it.

    python pipelines/build_tracks.py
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
from stereo_butterflai.catalog import track_schema                         # noqa: E402
from stereo_butterflai.io import tables                                    # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402
from stereo_butterflai.track import tracks as T                            # noqa: E402

from _w3_common import science_frames                                      # noqa: E402
from _w4_common import licensed_cells, promoted_cells                      # noqa: E402
from _w5_common import (edges_path, label_cube_path, nodes_path,           # noqa: E402
                        primary_key, set_tag, track_dir, track_sets,
                        tracker, tracks_path, work_hash_track)
from condition_cube import observer_wide                                   # noqa: E402
from track_objects import shard_dir                                        # noqa: E402

#: Per-node columns averaged onto the track, for W6 and W9.
EXTRA_MEAN = ("mu_centroid", "mu_mean", "peak_contrast", "mean_contrast",
              "eps_extrapolated_frac")

#: Three science frames where an observer's whole wedge is blanked -- W3
#: decision D2 masks it and keeps the frame.  A track that ends on one of
#: these did not necessarily die, so the flag travels with it.
WEDGE_DATES = ("2011-10-27", "2012-03-25", "2013-03-11")


def l0_per_position(frames: pd.DataFrame) -> np.ndarray:
    """Sub-Earth Carrington longitude per science-frame position, from W2."""
    w = observer_wide()[["t_obs", "carr_lon|Earth"]]
    m = frames.merge(w, on="t_obs", how="left")
    if m["carr_lon|Earth"].isna().any():
        raise SystemExit("a science frame has no ephemeris row; W2's "
                         "observers.parquet does not cover the science window")
    return m["carr_lon|Earth"].to_numpy(dtype=float)


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.parse_args()

    trkr = tracker()
    whash = work_hash_track()
    half = float(trkr["near_side_half_angle_deg"])
    policies = (str(trkr["identity_policy"]), str(trkr["identity_alternate"]))

    frames = science_frames().reset_index(drop=True)[["frame_index", "t_obs"]]
    l0 = l0_per_position(frames)
    wedge_pos = {int(i) for i, t in enumerate(frames["t_obs"])
                 if str(t)[:10] in WEDGE_DATES}

    print("W5 stage 3: tracks, as views of the stored lineage graph")
    print(f"  work hash  {whash[:16]}")
    print(f"  policies   {policies[0]} (primary), {policies[1]}")
    print(f"  near side  |lon - L0| <= {half:g} deg, L0 from W2's ephemeris")

    all_nodes, all_edges, all_tracks = [], [], []
    for ts in track_sets():
        tag = set_tag(ts)
        npath = shard_dir() / f"nodes_{tag}.parquet"
        epath = shard_dir() / f"edges_{tag}.parquet"
        if not npath.exists():
            print(f"  {tag:46s} MISSING -- run stage 2")
            continue
        nodes = pd.read_parquet(npath)
        edges = pd.read_parquet(epath)

        per_policy = []
        for pol in policies:
            n = T.assign_tracks(nodes, edges, pol)
            s = T.summarise(n, edges, policy=pol, frames=frames, l0_deg=l0,
                            half_angle_deg=half, extra_mean=EXTRA_MEAN)
            # A track that ends on a wedge-masked frame did not necessarily
            # die: a whole longitude band was blanked by design that day.
            ends = n.groupby("track_id")["pos"].max()
            s["ends_on_wedge_frame"] = s["track_id"].map(
                lambda t: int(ends.get(t, -1)) in wedge_pos)
            s = track_schema.stamp(
                s, detector=ts["detector"], rung=ts["rung"],
                min_area_deg2=ts["min_area_deg2"], eps_split=ts["eps_split"],
                rotation_law=ts["rotation_law"],
                max_gap_frames=ts["max_gap_frames"], policy=pol,
                role=ts["role"],
                primary=bool(ts["primary"] and pol == policies[0]))
            # The key columns identify the track set; `set_tag` is the ONE
            # name for that combination, written here so every reader selects
            # a track set the same way instead of re-deriving the rule.
            s["set_tag"] = tag
            all_tracks.append(s)
            per_policy.append((pol, n["track_id"].to_numpy()))

        for pol, tid in per_policy:
            nodes[f"track_id_{pol}"] = tid
        nodes["set_tag"] = tag
        edges["set_tag"] = tag
        all_nodes.append(nodes)
        all_edges.append(edges)
        n_pri = len(per_policy[0][1])
        print(f"  {tag:46s} {n_pri:7d} nodes -> "
              + ", ".join(f"{p}: {len(np.unique(t))}" for p, t in per_policy)
              + ("   <- PRODUCT" if ts["primary"] else ""))

    if not all_tracks:
        raise SystemExit("no shards found; run stage 2 first")

    nodes = pd.concat(all_nodes, ignore_index=True)
    edges = pd.concat(all_edges, ignore_index=True)
    trk = pd.concat(all_tracks, ignore_index=True)

    track_schema.validate(
        trk, required=("track_id", "n_nodes", "lifetime_days"),
        primary_key=primary_key(), licensed_cells=licensed_cells(),
        promoted_cells=promoted_cells(), policies=policies)

    tables.write_table(nodes, nodes_path())
    tables.write_table(edges, edges_path())
    tables.write_table(trk, tracks_path())
    print(f"\n  {len(nodes)} nodes   -> {nodes_path()}")
    print(f"  {len(edges)} edges   -> {edges_path()}")
    print(f"  {len(trk)} tracks  -> {tracks_path()}")

    p = trk[trk["primary"]]
    print(f"\nTHE PRODUCT ({primary_key()['detector']} "
          f"{primary_key()['rung']}x/{primary_key()['min_area_deg2']:.0f}deg2, "
          f"{primary_key()['rotation_law']}, gap "
          f"{primary_key()['max_gap_frames']}, {policies[0]}):")
    print(f"  {len(p)} tracks over {int(p.n_nodes.sum())} detections")
    print(f"  lifetime  median {p.lifetime_days.median():.2f} d, "
          f"mean {p.lifetime_days.mean():.2f} d, "
          f"max {p.lifetime_days.max():.2f} d")
    print(f"  {int((p.n_nodes == 1).sum())} single-detection tracks "
          f"({100 * (p.n_nodes == 1).mean():.1f}%)")
    # THE PRE-REGISTERED SURVIVAL STATISTIC IS VACUOUS -- defect D26.  A
    # transit is DEFINED as a far-side run inside one track, so every track
    # holding one survived it by construction.  Printed with that said out
    # loud, beside the entry/return counts that at least have an asymmetry
    # a failure could show up in.
    print(f"  far-side transits: {int(p.n_far_side_transits.sum())} over "
          f"{int(p.survived_transit.sum())} tracks that completed one")
    print(f"    survived_transit = "
          f"{p.loc[p.n_far_side_transits > 0, 'survived_transit'].mean():.3f} "
          f"BY CONSTRUCTION, not by measurement (D26)")
    ent, ret = int(p.n_far_side_entries.sum()), int(p.n_far_side_returns.sum())
    print(f"    entries {ent}, returns {ret} -> continuity "
          f"{ret / max(1, ent):.4f}  (still conditions on the crossing)")
    print(f"    tracks ending on the far side: "
          f"{int(p.ends_on_far_side.sum())}, starting there: "
          f"{int(p.starts_on_far_side.sum())}")
    print(f"  truncated by the series ends: "
          f"{int((p.truncated_start | p.truncated_end).sum())}")
    print(f"  ending on a wedge-masked frame: "
          f"{int(p.ends_on_wedge_frame.sum())} (flagged, never dropped)")

    write_manifest(track_dir() / "tracks.manifest.json", build_manifest(
        step="W5",
        inputs=[shard_dir()],
        outputs=[nodes_path(), edges_path(), tracks_path()],
        params={"track_section_hash": whash,
                "policies": list(policies), "primary": primary_key(),
                "near_side_half_angle_deg": half,
                "n_nodes": int(len(nodes)), "n_edges": int(len(edges)),
                "n_tracks": int(len(trk)),
                "note": "Both pre-registered identity policies are written. "
                        "Headline A must be quotable under both; reporting "
                        "one alone would put a free parameter under the "
                        "headline (hazard H3)."}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
