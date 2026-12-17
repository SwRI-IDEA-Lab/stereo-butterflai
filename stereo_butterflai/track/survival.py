"""The three readings of "did this region survive its Earth-blind passage".

:mod:`passages` builds the denominator -- every passage a region entered.
This module answers, for each of those passages, whether the region was still
there when its longitude came back.  There is no single honest answer to that,
so there are three, and **all three are reported for every passage row**.

    S1  track identity        same ``track_id``                  lower bound
    S2  lineage connectivity  reachable over real merges/splits  PRIMARY
    S3  spatial recurrence    an object in that PLACE            upper bound

Each is a predicate over columns **already on disk**.  Nothing is
re-associated, so the three can never disagree about what overlapped what --
only about what that overlap means for identity.  That is the same property
``tracks.edge_is_identity`` establishes for the two identity policies, and it
is the reason the ladder is a property of one table rather than of three runs.

WHY S2 IS PRIMARY (PI, 2026-12-16)
----------------------------------
S1 inherits hazard H3 whole.  It is policy-dependent by a factor of four --
53 completed transits under ``strict`` against 216 under ``dominant_parent``
-- and under ``strict`` a single grazing touch on the far side ends a life.
S3 answers a different question, whether there is still a region in that
*place*, which is the nest question and which means nothing without a chance
null.  S2 asks whether the physical region is still there as a connected
structure, allows the merges and splits that are the dominant failure mode,
and is **policy-free**: one more reduction over the one stored graph.

S2's edge set uses ``tracker.merge_split_min_fraction`` (0.20), the constant
that already separates a real merge partner from a grazing contact and that
``lineage.classify`` already makes ``kind`` a pure function of.  No new
threshold is introduced.

S2'S RISK, AND WHY PURITY IS A COLUMN
-------------------------------------
A large envelope can absorb a neighbour, carry it round the back and
"survive" trivially -- the complex survived, not the region.  That is W6's
purity problem verbatim, and it takes W6's answer: :func:`passage_purity`
counts the distinct pre-crossing identities that are S2-connected inside the
passage's own window, it is reported as a **column and never a cut**, and the
``clean`` subset (purity == 1) was named in the pre-registration before the
run.  **Count passages, not rows** -- W6's recurrence table read 131 rows and
5 distinct pairs.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .. import grid

__all__ = ["s2_edge_mask", "max_reachable_pos", "s1_survived", "s2_survived",
           "s3_survived", "passage_purity", "DEFINITIONS"]

#: The pre-registered ladder, in order.  ``config._validate`` refuses a
#: config that drops one: a bound that is dropped cannot be quoted against
#: the headline.
DEFINITIONS = ("s1_track_identity", "s2_lineage_connectivity",
               "s3_spatial_recurrence")


def s2_edge_mask(edges: pd.DataFrame, min_fraction: float) -> np.ndarray:
    """Edges that carry a REAL merge or split, not a grazing contact.

    ``max(frac_of_parent, frac_of_child) >= min_fraction``, OR ``mutual``.
    Both parts are
    stored, so this is a pure predicate and a reader can re-derive it -- or
    apply a different fraction to the same graph -- without re-associating
    anything.  That is why ``merge_split_min_fraction`` was never swept:
    ``kind`` is already a pure function of the stored measurements and this
    one constant.
    """
    fp = edges["frac_of_parent"].to_numpy(dtype=float)
    fc = edges["frac_of_child"].to_numpy(dtype=float)
    real = np.maximum(fp, fc) >= float(min_fraction)
    # ...OR the edge carries identity at all.  A `mutual` edge is each
    # endpoint's own largest overlap, and 28 of this set's 21 109 strict
    # identity edges (0.133%) sit BELOW the 0.20 fraction -- a region whose
    # largest partner is a small one.  Without the union, S1 could hold
    # where S2 failed and the ladder would not be ordered, which
    # verify_w10.py caught.  `mutual` is a stored column and not a policy,
    # so S2 stays policy-free.
    return real | edges["mutual"].to_numpy(dtype=bool)


def _node_index(nodes: pd.DataFrame) -> dict[tuple[int, int], int]:
    return {(int(p), int(l)): i for i, (p, l)
            in enumerate(zip(nodes["pos"], nodes["label"]))}


def max_reachable_pos(nodes: pd.DataFrame, edges: pd.DataFrame,
                      mask: np.ndarray) -> np.ndarray:
    """For each node, the latest ``pos`` reachable from it over ``mask`` edges.

    One reverse sweep in descending ``pos``, O(V + E).  Correct because the
    graph is a time-ordered DAG: every edge goes strictly forward in ``pos``,
    so a node's answer depends only on nodes already processed.

    WHY A MAXIMUM IS ENOUGH, and this is the subtle part.  We want "can this
    node reach the return WINDOW", not "can it reach some later position".
    Those coincide here because an edge spans at most ``max_gap_frames`` + 1
    positions (2 + 1 = 3) while the return window is wider than that, so a
    path that gets past the window's near edge cannot step over the window
    entirely.  :func:`s2_survived` asserts the window is wide enough rather
    than assuming it.
    """
    idx = _node_index(nodes)
    pos = nodes["pos"].to_numpy(dtype=np.int64)
    best = pos.copy()

    e = edges.loc[np.asarray(mask, dtype=bool)]
    src, dst = [], []
    for pf, lf, pt, lt in zip(e["pos_from"], e["label_from"],
                              e["pos_to"], e["label_to"]):
        a = idx.get((int(pf), int(lf)))
        b = idx.get((int(pt), int(lt)))
        if a is not None and b is not None:
            src.append(a)
            dst.append(b)
    if not src:
        return best
    src = np.asarray(src, dtype=np.int64)
    dst = np.asarray(dst, dtype=np.int64)

    order = np.argsort(-pos[src], kind="stable")
    for k in order:
        a, b = src[k], dst[k]
        if best[b] > best[a]:
            best[a] = best[b]
    return best


def s1_survived(crossings: pd.DataFrame, nodes: pd.DataFrame,
                policy: str) -> np.ndarray:
    """S1: the crossing node's TRACK still exists at the return window.

    The lower bound, and the one the literature will be compared against:
    it is the canonical rule, and under ``strict`` it terminates identity at
    every merge and split.  Reported under both policies, because the gap
    between them IS the result's sensitivity to hazard H3.
    """
    tid_col = f"track_id_{policy}"
    last = nodes.groupby(tid_col)["pos"].max()
    reach = crossings["track_id"].map(last).to_numpy(dtype=float)
    lo = crossings["return_pos_lo"].to_numpy(dtype=float)
    return (crossings["returns_within_series"].to_numpy(dtype=bool)
            & np.isfinite(reach) & (reach >= lo))


def s2_survived(crossings: pd.DataFrame, nodes: pd.DataFrame,
                reach: np.ndarray, *, max_gap_frames: int = 2) -> np.ndarray:
    """S2 (PRIMARY): the region is still CONNECTED at the return window.

    ``reach`` is :func:`max_reachable_pos` over the S2 edge set.
    """
    idx = _node_index(nodes)
    key = list(zip(crossings["pos"].astype(int), crossings["label"].astype(int)))
    where = np.array([idx.get(k, -1) for k in key], dtype=np.int64)
    if (where < 0).any():
        raise ValueError("a crossing names a node that is not in the node "
                         "table; passages and survival were built from "
                         "different track sets")
    lo = crossings["return_pos_lo"].to_numpy(dtype=np.int64)
    hi = crossings["return_pos_hi"].to_numpy(dtype=np.int64)
    ok = crossings["returns_within_series"].to_numpy(dtype=bool)
    # The window must be wider than one edge can step, or a path could leap
    # over it and `max_reachable_pos`'s maximum would overstate the answer.
    span = (hi - lo)[ok]
    if span.size and int(span.min()) <= int(max_gap_frames):
        raise ValueError(
            f"return window spans {int(span.min())} positions but an edge can "
            f"step {int(max_gap_frames) + 1}: widen "
            "preregistered.survival.passage.return_tolerance_days, or "
            "max_reachable_pos may report a path that steps OVER the window.")
    return ok & (reach[where] >= lo)


def s3_survived(crossings: pd.DataFrame, nodes: pd.DataFrame, *,
                tol_lat_deg: float, tol_lon_deg: float,
                area_ratio_range: tuple[float, float] = (0.25, 4.0),
                ) -> np.ndarray:
    """S3: an object of comparable size sits in that PLACE at the return.

    Lineage is ignored entirely -- this is the nest question, and it is the
    upper bound.  It can match by coincidence, which is why it means nothing
    without the place-matched null, and why its tolerances are DERIVED from
    that null rather than chosen (``preregistered.survival.s3``).
    """
    lo_r, hi_r = float(area_ratio_range[0]), float(area_ratio_range[1])
    by_pos: dict[int, np.ndarray] = {}
    npos = nodes["pos"].to_numpy(dtype=np.int64)
    nlon = nodes["lon"].to_numpy(dtype=float)
    nlat = nodes["lat"].to_numpy(dtype=float)
    nar = nodes["area_deg2"].to_numpy(dtype=float)
    order = np.argsort(npos, kind="stable")
    uniq, starts = np.unique(npos[order], return_index=True)
    for u, a, b in zip(uniq, starts, list(starts[1:]) + [len(order)]):
        by_pos[int(u)] = order[a:b]

    out = np.zeros(len(crossings), dtype=bool)
    plon = crossings["lon_predicted_at_return"].to_numpy(dtype=float)
    plat = crossings["lat"].to_numpy(dtype=float)
    par = crossings["area_at_crossing"].to_numpy(dtype=float)
    lo = crossings["return_pos_lo"].to_numpy(dtype=np.int64)
    hi = crossings["return_pos_hi"].to_numpy(dtype=np.int64)
    ok = crossings["returns_within_series"].to_numpy(dtype=bool)

    for i in np.flatnonzero(ok):
        for q in range(int(lo[i]), int(hi[i]) + 1):
            cand = by_pos.get(q)
            if cand is None or not len(cand):
                continue
            # grid.lon_delta, so a match across Carrington 0/360 is 3 deg and
            # not 357 (defect D12's axis).
            dlon = np.abs(grid.lon_delta(nlon[cand], plon[i]))
            dlat = np.abs(nlat[cand] - plat[i])
            ratio = np.divide(nar[cand], max(par[i], 1e-12))
            hit = ((dlon <= float(tol_lon_deg)) & (dlat <= float(tol_lat_deg))
                   & (ratio >= lo_r) & (ratio <= hi_r))
            if hit.any():
                out[i] = True
                break
    return out


def passage_purity(crossings: pd.DataFrame, nodes: pd.DataFrame,
                   edges: pd.DataFrame, mask: np.ndarray, *,
                   max_component: int = 20000) -> pd.DataFrame:
    """How many distinct pre-crossing identities share S2's surviving component.

    W6's concurrency purity, asked of a passage instead of a track.  A
    complex that carries six regions round the back and comes back as one
    object has "survived" six passages in S2's sense while meaning none of
    them -- W6's seven-group complex asserting 21 pairs, one workstream on.

    **A COLUMN, NEVER A CUT** (``purity_is_a_cut: false``).  The headline is
    quoted with this distribution beside it, and the ``clean`` subset
    (purity == 1) was named before the run.

    Computed by a forward sweep over each passage's OWN window, which is
    bounded (~27 positions at 12 h), so the component stays small unless it
    really is a complex -- which is exactly the case worth knowing about.
    Two regions that MERGE are siblings, not ancestors, so a forward-only
    sweep from one never reaches the other: the sweep therefore records
    which crossings visited each node and unions any two that share one.
    ``saturated`` flags any that hit ``max_component`` rather than reporting
    a number the sweep did not finish.
    """
    idx = _node_index(nodes)
    pos = nodes["pos"].to_numpy(dtype=np.int64)
    e = edges.loc[np.asarray(mask, dtype=bool)]
    adj: dict[int, list[int]] = {}
    for pf, lf, pt, lt in zip(e["pos_from"], e["label_from"],
                              e["pos_to"], e["label_to"]):
        a = idx.get((int(pf), int(lf)))
        b = idx.get((int(pt), int(lt)))
        if a is not None and b is not None:
            adj.setdefault(a, []).append(b)

    # Which nodes are themselves a qualifying crossing: those are the
    # identities that can be confused with one another.
    cross_at = {idx[(int(p), int(l))]: int(c)
                for p, l, c in zip(crossings["pos"], crossings["label"],
                                   crossings["crossing_id"])
                if (int(p), int(l)) in idx}

    # TWO REGIONS THAT MERGE ARE SIBLINGS, NOT ANCESTORS.  A forward-only
    # sweep from one of them never reaches the other -- it reaches the
    # envelope they both flow into.  So the sweep records WHICH crossings
    # visited each node, and any two crossings sharing a node are unioned:
    # if their futures touch, both identities are confused, symmetrically.
    n_cross = len(crossings)
    parent = list(range(n_cross))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)

    visited_by: dict[int, int] = {}       # node -> first crossing that saw it
    saturated = np.zeros(n_cross, dtype=bool)

    for i, (p0, l0_, hi) in enumerate(zip(crossings["pos"],
                                          crossings["label"],
                                          crossings["return_pos_hi"])):
        start = idx.get((int(p0), int(l0_)))
        limit = int(hi)
        if start is None or limit < 0:
            continue
        seen = {start}
        stack = [start]
        while stack:
            if len(seen) >= int(max_component):
                saturated[i] = True
                break
            u = stack.pop()
            owner = visited_by.get(u)
            if owner is None:
                visited_by[u] = i
            elif owner != i:
                union(owner, i)
            for v in adj.get(u, ()):
                if v in seen or pos[v] > limit:
                    continue
                seen.add(v)
                stack.append(v)

    size: dict[int, int] = {}
    roots = [find(i) for i in range(n_cross)]
    for r in roots:
        size[r] = size.get(r, 0) + 1
    purity = np.array([size[r] for r in roots], dtype=np.int64)

    return pd.DataFrame({"crossing_id": crossings["crossing_id"].to_numpy(),
                         "purity": purity,
                         "purity_saturated": saturated})
