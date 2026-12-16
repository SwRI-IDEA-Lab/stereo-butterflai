#!/usr/bin/env python
"""The W5 figure set, light and dark, into output/figures/w5/.

t01 one long-lived region's lineage  ·  t02 lifetime across the gap ladder ·
t03 what the four rotation laws move  ·  t04 MEASURED drift against latitude
over all four published laws  ·  t05 the tracker's own events in sub-observer
longitude (reported, NOT a gate)  ·  t06 far-side transits and survival  ·
t07 the near-side-blinded control  ·  t08 blending in track space  ·
t09 the fixture's AOGM/TRA with the reversal and decimation diagnostics.

Each figure is skipped, with a line saying so, if the stage that produces its
input has not run.  An empty panel would imply a measurement nobody made.

    python pipelines/make_w5_figures.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai.viz import w5 as viz                            # noqa: E402
from _w5_common import (blending_path, blinded_path, drift_path,   # noqa: E402
                        event_profile_path,
                        drift_profile_path,
                        edges_path, events_path, nodes_path,
                        primary_track_set, scores_path, set_tag,
                        track_sets, tracker, tracks_path, track_dir)


def _read(p: Path, what: str):
    if not p.exists():
        print(f"  skipped {what}: {p.name} not built yet")
        return None
    return pd.read_parquet(p)


def pick_showpiece(nodes: pd.DataFrame, tracks: pd.DataFrame,
                   tag: str, policy: str) -> int | None:
    """The track t01 draws: the LONGEST one under the ALTERNATE policy.

    The alternate (`dominant_parent`) carries identity through merges and
    splits, so its longest track is the one the primary (`strict`) policy
    cuts into the most pieces -- which is exactly what the figure is for.
    Picking the longest *strict* track would pick one that poses no question:
    the showpiece W5 drew first had 108 nodes under both policies, so the
    comparison had nothing to show.  Reproducible from the track table.
    """
    tt = tracks[(tracks["set_tag"] == tag) & (tracks["policy"] == policy)]
    if not len(tt):
        return None
    return int(tt.sort_values("n_nodes", ascending=False)["track_id"].iloc[0])


def main() -> int:
    trk = tracker()
    prim = primary_track_set()
    tag = set_tag(prim)
    out_dir = ROOT / "output" / "figures" / "w5"
    out_dir.mkdir(parents=True, exist_ok=True)

    print("W5 figures")
    print(f"  primary track set  {tag}")
    print(f"  identity policy    {trk['identity_policy']} "
          f"(alternate: {trk['identity_alternate']})")

    nodes = _read(nodes_path(), "t01 lineage (nodes)")
    edges = _read(edges_path(), "t01/t03 lineage (edges)")
    tracks = _read(tracks_path(), "t02/t03/t06 tracks")
    profile = _read(drift_profile_path(), "t04 drift profile")
    drifts = _read(drift_path(), "t04 drift spans")
    events = _read(events_path(), "t05 event longitudes")
    eprof = _read(event_profile_path(), "t05 event longitude profiles")
    blinded = _read(blinded_path(),
                    "t07 blinded control")
    blending = _read(blending_path(),
                     "t08 blending in track space")
    scores = _read(scores_path(), "t09 lineage scores")

    # Every panel is the PRIMARY track set unless it is explicitly a
    # sensitivity panel, so the restriction happens once, here, rather than
    # being remembered in nine places.
    showpiece = None
    if nodes is not None and tracks is not None:
        showpiece = pick_showpiece(nodes, tracks, tag,
                                   trk["identity_alternate"])
        if showpiece is not None:
            print(f"  t01 showpiece      track {showpiece}")
        nodes = nodes[nodes["set_tag"] == tag]
    if edges is not None:
        e_all = edges
        edges = edges[edges["set_tag"] == tag]

    sens = tracks
    if profile is not None and "set_tag" in profile.columns:
        profile = profile[profile["set_tag"] == tag]
        if "policy" in profile.columns:
            profile = profile[profile["policy"] == trk["drift_policy"]]
    if drifts is not None and "set_tag" in drifts.columns:
        drifts = drifts[(drifts["set_tag"] == tag)
                        & (drifts["policy"] == trk["drift_policy"])]
    if events is not None and "set_tag" in events.columns:
        events = events[events["set_tag"] == tag]
    if eprof is not None and "set_tag" in eprof.columns:
        eprof = eprof[eprof["set_tag"] == tag]
    if blinded is not None and "set_tag" in blinded.columns:
        blinded = blinded[blinded["set_tag"] == tag]

    # t02 and t03 are sensitivity panels and keep the WHOLE grid: if the gap
    # horizon or the rotation law moved the answer, that is the finding.
    lad_tracks = None
    if sens is not None:
        lad = [t for t in track_sets()
               if t["detector"] == prim["detector"] and t["rung"] == prim["rung"]
               and t["min_area_deg2"] == prim["min_area_deg2"]]
        lad_tracks = sens[sens["set_tag"].isin({set_tag(t) for t in lad})]

    made = viz.all_figures(
        out_dir, nodes=nodes, edges=edges, tracks=lad_tracks,
        showpiece=showpiece, ladder=trk["gap_ladder"], profile=profile,
        drifts=drifts, events=events, profiles=eprof, blinded=blinded,
        blending=blending, scores=scores)
    for p in made:
        print(f"  wrote {p}")
    print(f"{len(made)} files in {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
