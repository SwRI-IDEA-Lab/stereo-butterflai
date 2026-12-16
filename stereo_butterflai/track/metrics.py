"""Is the lineage any good?  Scored where truth exists, checked where it does not.

THE HONEST POSITION.  There is no ground truth for tracks of real active
regions, and OUTLINE section 8 records how badly that bites: SCSS-Net reports
IoU from **0.28 to 0.78 on the same images**, varying only by which algorithm
supplied the reference masks -- a spread larger than any architecture effect.
So this module does three separate things and never pretends they are one:

1. **Score against truth where truth is designed in.**  The synthetic fixture
   carries a deliberate merge (frames 3->4), a deliberate split (5->6), a
   birth and a death.  :func:`aogm` is the Cell Tracking Challenge's
   Acyclic Oriented Graph Matching measure -- the only published tracking
   metric that scores SPLIT errors, which is the error this project is most
   exposed to (hazard H3).
2. **Check self-consistency where truth does not exist.**
   :func:`reverse_agreement` tracks the series backwards: a symmetric
   association rule must return the identical edge set, so any discrepancy is
   a measured defect rate rather than an opinion.
3. **Bound the cadence dependence.**  :func:`fragmentation` compares tracks
   built at 12 h against tracks built on every other frame.  If halving the
   cadence shatters the tracks, the lifetimes belong to the cadence.

WEIGHTS ARE THE PUBLISHED ONES, NOT TUNED HERE.  AOGM's defaults come from the
Cell Tracking Challenge: node split 5, false negative 10, false positive 1,
edge delete 1, edge add 1.5, edge semantics 1.  They are exposed as an
argument so a reader can see what they are, and changed by nobody.
"""

from __future__ import annotations

from typing import Hashable, Mapping

import numpy as np
import pandas as pd

__all__ = ["AOGM_WEIGHTS", "aogm", "match_by_containment", "reverse_agreement",
           "fragmentation"]

#: Cell Tracking Challenge defaults (Matula et al. 2015).  Not tuned here.
AOGM_WEIGHTS = {"ns": 5.0, "fn": 10.0, "fp": 1.0,
                "ed": 1.0, "ea": 1.5, "ec": 1.0}


def match_by_containment(labels: np.ndarray, lon, lat) -> np.ndarray:
    """Which label contains each ``(lon, lat)``; 0 for none.

    Containment, not proximity: the same rule W4's KMAS benchmark uses and the
    one OUTLINE section 6(a) chose over centroid distance.  A nearest-object
    fallback would quietly turn a miss into a match.
    """
    from .. import grid
    return labels[grid.lat_index(np.asarray(lat)),
                  grid.lon_index(np.asarray(lon))]


def aogm(gt_nodes: set, gt_edges: set,
         comp_nodes: set, comp_edges: set,
         matching: Mapping[Hashable, Hashable],
         weights: Mapping[str, float] | None = None) -> dict:
    """AOGM and TRA for one tracking result against a ground-truth graph.

    ``matching`` maps a ground-truth node key to the computed node key that
    represents it; a ground-truth node absent from the mapping is a false
    negative.  Nodes and edges are opaque hashables, so the same function
    scores the synthetic fixture and anything a later workstream labels.

    ``TRA = 1 - min(AOGM, AOGM_0) / AOGM_0``, where ``AOGM_0`` is the cost of
    building the ground-truth graph from nothing.  TRA = 1 is perfect; 0 is no
    better than starting from an empty graph.
    """
    w = dict(AOGM_WEIGHTS)
    if weights:
        w.update(weights)

    matched_gt = {g for g in gt_nodes if g in matching}
    fn = len(gt_nodes) - len(matched_gt)

    # A computed node standing in for more than one ground-truth node is a
    # NODE SPLIT error -- the under-segmentation this project calls blending.
    used: dict[Hashable, int] = {}
    for g in matched_gt:
        c = matching[g]
        used[c] = used.get(c, 0) + 1
    ns = sum(v - 1 for v in used.values() if v > 1)
    fp = len(comp_nodes - set(used))

    fwd = {g: matching[g] for g in matched_gt}
    gt_mapped = {(fwd[u], fwd[v]) for u, v in gt_edges
                 if u in fwd and v in fwd}
    inner = {(u, v) for u, v in comp_edges
             if u in set(used) and v in set(used)}
    ea = len(gt_mapped - inner)          # a true edge the tracker missed
    ed = len(inner - gt_mapped)          # an edge the tracker invented
    ec = 0.0                             # no edge semantics in the truth graph

    cost = (w["ns"] * ns + w["fn"] * fn + w["fp"] * fp
            + w["ed"] * ed + w["ea"] * ea + w["ec"] * ec)
    aogm0 = w["fn"] * len(gt_nodes) + w["ea"] * len(gt_edges)
    tra = 1.0 - min(cost, aogm0) / aogm0 if aogm0 > 0 else float("nan")
    return {"aogm": float(cost), "aogm0": float(aogm0), "tra": float(tra),
            "ns": int(ns), "fn": int(fn), "fp": int(fp),
            "ed": int(ed), "ea": int(ea),
            "n_gt_nodes": len(gt_nodes), "n_gt_edges": len(gt_edges),
            "n_comp_nodes": len(comp_nodes), "n_comp_edges": len(comp_edges)}


def _edge_keys(edges: pd.DataFrame) -> set:
    return {(int(r.pos_from), int(r.label_from), int(r.pos_to), int(r.label_to))
            for r in edges.itertuples(index=False)}


def reverse_agreement(edges_fwd: pd.DataFrame, edges_rev: pd.DataFrame,
                      n_positions: int) -> dict:
    """Does tracking the series backwards give the same edges?

    The reversed run's position ``p`` is the forward run's ``n - 1 - p``, and
    a reversed edge ``a -> b`` is the forward edge ``b -> a``.  Mutual maximum
    overlap is symmetric, so the two edge sets should agree exactly; gap
    closing is the asymmetric part (it looks ahead from unmatched parents), so
    any disagreement is expected to live there and is reported split out.
    """
    f = _edge_keys(edges_fwd)
    r = set()
    for pf, lf, pt, lt in _edge_keys(edges_rev):
        r.add((n_positions - 1 - pt, lt, n_positions - 1 - pf, lf))
    both = f & r
    union = f | r
    return {"n_forward": len(f), "n_reverse": len(r), "n_agree": len(both),
            "n_only_forward": len(f - r), "n_only_reverse": len(r - f),
            "jaccard": (len(both) / len(union)) if union else float("nan")}


def fragmentation(tracks_full: pd.DataFrame, tracks_decimated: pd.DataFrame,
                  *, decimation: int = 2) -> dict:
    """How much do tracks shatter when the cadence is halved?

    Not a pass/fail.  A longer cadence SHOULD lose the shortest tracks, so the
    comparison is reported as a ratio of counts and of median lifetime, with
    the expected direction stated, rather than scored against a threshold
    nobody registered.
    """
    def med(t):
        return float(t["lifetime_days"].median()) if len(t) else float("nan")
    return {"n_tracks_full": int(len(tracks_full)),
            "n_tracks_decimated": int(len(tracks_decimated)),
            "decimation": int(decimation),
            "median_lifetime_full_d": med(tracks_full),
            "median_lifetime_decimated_d": med(tracks_decimated),
            "track_count_ratio": (len(tracks_decimated) / len(tracks_full)
                                  if len(tracks_full) else float("nan"))}
