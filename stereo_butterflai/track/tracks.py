"""Tracks: deterministic VIEWS of the stored lineage graph, under a policy.

W7 asks for "track" and "object" to be separated the way SHARP/SMARP do.  This
module is where that separation is made concrete, and it is made by computing
tracks **from** the graph rather than instead of it.  The graph is written
once; a policy is a predicate over its edges; a track is a chain.  Nothing is
re-associated, so two policies can never disagree about what overlapped what --
only about what that overlap means for identity.

THE TWO POLICIES, AND WHY BOTH ARE REPORTED
-------------------------------------------
Hazard H3.  The canonical solar rule (DeForest et al. 2007) **terminates
identity at every merge and split**, and its authors warn lifetimes from such
tracking "should be considered weak".  But Headline A is a survival
measurement, and 440 of 2446 frames already carry W4's ``one_object_dominates``
flag -- large plage envelopes touching is common, and under a strict rule every
touch ends a life.  Reporting one policy alone would put a free parameter
underneath the headline number.

* ``strict`` -- identity continues only through a 1:1 mutual maximum overlap.
  A merge ends every parent's track and starts the child's; a split ends the
  parent's and starts every child's.  **Primary**, because it is the
  conservative reading and the one the literature will be compared against.
* ``dominant_parent`` -- identity follows the mutual maximum overlap whatever
  the event, so the area-weighted largest parent carries the identity through a
  merge and the largest child through a split, with the event flagged on the
  node.  The other partners still end or begin.

BOTH ARE ONE PREDICATE OVER STORED COLUMNS, which is the point:

    dominant_parent :  edge.mutual
    strict          :  edge.mutual and edge.n_parents == 1 and edge.n_children == 1

``mutual`` already *is* the dominant-parent rule -- it marks the edge where
each endpoint is the other's largest overlap -- so the two policies differ by
exactly the merge/split clause and by nothing else.  That also makes the
matching property easy to state and to check: a mutual edge set gives every
node at most one parent and at most one child, so a track is a simple chain
and no node can belong to two tracks.  :func:`assign_tracks` asserts it.

FAR-SIDE TRANSITS, THE HEADLINE A PRIMITIVE
-------------------------------------------
A transit is ``near -> far -> near`` **within one track**: the region was
Earth-visible, went round the back, and came back as the same track.  That is
precisely the event Greenwich, Debrecen and KMAS cannot record, because they
mint a new identifier for a far-side survivor -- the degeneracy ButterflAI 2.0
called structural.  Near-side-ness is ``|lon - L0| <= near_side_half_angle_deg``
with ``L0`` from W2's ephemeris, **never** from ``grid.L0_closed_form``, whose
error is a ~1.4 deg ANNUAL oscillation (defect D9).

W5 counts transits and reports survival.  It does not make the Headline A
claim: that is W10's, with W9's null underneath it.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .. import grid

__all__ = ["POLICIES", "edge_is_identity", "assign_tracks", "summarise",
           "TRACK_COLUMNS", "_crossings"]

POLICIES = ("strict", "dominant_parent")

TRACK_COLUMNS = (
    "track_id", "policy", "n_nodes",
    "first_frame", "last_frame", "first_pos", "last_pos",
    "t_start", "t_end", "lifetime_days",
    "lon_first", "lon_last", "lat_mean", "lat_first",
    "area_peak_deg2", "area_mean_deg2", "frame_of_peak",
    "n_gap_edges", "max_gap_used", "ends_in_merge", "ends_in_split",
    "starts_in_merge", "starts_in_split",
    "truncated_start", "truncated_end",
    "n_far_side_transits", "survived_transit",
    "n_far_side_entries", "n_far_side_returns",
    "ends_on_far_side", "starts_on_far_side",
    "n_near_side_nodes", "n_far_side_nodes",
)


def edge_is_identity(edges: pd.DataFrame, policy: str) -> np.ndarray:
    """Which edges carry identity forward under ``policy``.

    A pure predicate over columns already on disk, so a reader can re-derive
    either policy -- or invent a third -- without re-running association.
    """
    if policy not in POLICIES:
        raise ValueError(f"identity policy {policy!r} must be one of {POLICIES}")
    mutual = edges["mutual"].to_numpy(dtype=bool)
    if policy == "dominant_parent":
        return mutual
    return (mutual
            & (edges["n_parents"].to_numpy() == 1)
            & (edges["n_children"].to_numpy() == 1))


def assign_tracks(nodes: pd.DataFrame, edges: pd.DataFrame,
                  policy: str) -> pd.DataFrame:
    """Add a ``track_id`` to every node by walking the policy's chains.

    Union-find over the identity edges.  Because those edges form a matching,
    each component is a path and ``track_id`` is well defined; the assertion
    below is not decoration -- a duplicated in- or out-edge would silently
    merge two physically distinct regions into one lifetime, which is the
    single most damaging thing this module could do quietly.
    """
    nodes = nodes.copy()
    key = list(zip(nodes["pos"].astype(int), nodes["label"].astype(int)))
    index = {k: i for i, k in enumerate(key)}
    parent = np.arange(len(nodes))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    if len(edges):
        keep = edges.loc[edge_is_identity(edges, policy)]
        seen_out: set[tuple[int, int]] = set()
        seen_in: set[tuple[int, int]] = set()
        for r in keep.itertuples(index=False):
            a = (int(r.pos_from), int(r.label_from))
            b = (int(r.pos_to), int(r.label_to))
            if a in seen_out or b in seen_in:
                raise AssertionError(
                    f"identity edges are not a matching under {policy!r}: "
                    f"{a} -> {b} would give a node two identities.  That "
                    "would fuse two regions into one lifetime silently.")
            seen_out.add(a)
            seen_in.add(b)
            ia, ib = index[a], index[b]
            ra, rb = find(ia), find(ib)
            if ra != rb:
                parent[rb] = ra

    roots = np.array([find(i) for i in range(len(nodes))])
    _, track_id = np.unique(roots, return_inverse=True)
    nodes["track_id"] = track_id.astype("int64")
    nodes["policy"] = str(policy)
    return nodes


def _crossings(near: np.ndarray) -> tuple[int, int]:
    """``(n_entries, n_returns)``: near->far and far->near steps in one track.

    READ THIS BEFORE QUOTING A SURVIVAL FRACTION.  Neither of these, nor
    :func:`_transits`, carries the failures that a survival statistic needs
    in its denominator.  An *entry* is a near-side node followed by a
    far-side node **in the same track**, so a region whose identity is lost
    exactly at the crossing contributes no entry: the track simply ends, and
    the far-side detections become a different track.  Every one of these
    quantities therefore conditions on the crossing having already succeeded.

    They are published because they bound the tracker's continuity, which is
    a real and useful number, and because W10 needs the raw material.  They
    are NOT a measurement of whether an active region survives a far-side
    passage.  See the W5 report, defect D26.
    """
    near = np.asarray(near, dtype=bool)
    if near.size < 2:
        return 0, 0
    ent = int((near[:-1] & ~near[1:]).sum())
    ret = int((~near[:-1] & near[1:]).sum())
    return ent, ret


def _transits(near: np.ndarray) -> tuple[int, int, int]:
    """``(n_transits, n_near, n_far)`` for one track's near-side flags in time.

    A transit is a maximal run of far-side epochs with a near-side epoch on
    BOTH sides, inside the same track.  A track that merely starts or ends on
    the far side has not completed a passage, and counting it as one would
    inflate survival with the series' own truncation.
    """
    near = np.asarray(near, dtype=bool)
    n_near, n_far = int(near.sum()), int((~near).sum())
    if n_near == 0 or n_far == 0:
        return 0, n_near, n_far
    idx = np.flatnonzero(near)
    first, last = idx[0], idx[-1]
    interior = near[first:last + 1]
    # Count maximal runs of False strictly inside the near-side envelope.
    runs = 0
    prev = True
    for v in interior:
        if not v and prev:
            runs += 1
        prev = bool(v)
    return runs, n_near, n_far


def summarise(nodes: pd.DataFrame, edges: pd.DataFrame, *,
              policy: str, frames: pd.DataFrame, l0_deg: np.ndarray,
              half_angle_deg: float = 90.0,
              extra_mean: tuple[str, ...] = ()) -> pd.DataFrame:
    """One row per track.  ``nodes`` must already carry ``track_id``.

    ``l0_deg`` is the sub-Earth Carrington longitude per sequence position,
    taken from W2's ephemeris table.  It is a required argument rather than
    something computed here, so there is no path by which a closed-form L0
    could sneak in (defect D9, hard rule 11).
    """
    frames = frames.reset_index(drop=True)
    t = pd.to_datetime(frames["t_obs"], utc=True).to_numpy()
    l0_deg = np.asarray(l0_deg, dtype=float)

    n = nodes.sort_values(["track_id", "pos"]).copy()
    cmd = grid.lon_delta(n["lon"].to_numpy(), l0_deg[n["pos"].to_numpy()])
    n["near_side"] = np.abs(cmd) <= float(half_angle_deg)

    gap_by_node: dict[tuple[int, int], int] = {}
    if len(edges):
        ident = edges.loc[edge_is_identity(edges, policy)]
        for r in ident.itertuples(index=False):
            if r.gap_frames:
                gap_by_node[(int(r.pos_to), int(r.label_to))] = int(r.gap_frames)
    n["gap_in"] = [gap_by_node.get((int(p), int(l)), 0)
                   for p, l in zip(n["pos"], n["label"])]

    last_pos = int(frames.index.max())
    rows = []
    for tid, g in n.groupby("track_id", sort=True):
        g = g.sort_values("pos")
        pos = g["pos"].to_numpy()
        area = g["area_deg2"].to_numpy()
        tr, n_near, n_far = _transits(g["near_side"].to_numpy())
        n_ent, n_ret = _crossings(g["near_side"].to_numpy())
        peak = int(np.argmax(area))
        row = {
            "track_id": int(tid), "policy": str(policy), "n_nodes": int(len(g)),
            "first_frame": int(g["frame_index"].iloc[0]),
            "last_frame": int(g["frame_index"].iloc[-1]),
            "first_pos": int(pos[0]), "last_pos": int(pos[-1]),
            "t_start": t[pos[0]], "t_end": t[pos[-1]],
            "lifetime_days": float((t[pos[-1]] - t[pos[0]])
                                   / np.timedelta64(1, "D")),
            "lon_first": float(g["lon"].iloc[0]),
            "lon_last": float(g["lon"].iloc[-1]),
            "lat_mean": float(np.average(g["lat"].to_numpy(), weights=area)),
            "lat_first": float(g["lat"].iloc[0]),
            "area_peak_deg2": float(area.max()),
            "area_mean_deg2": float(area.mean()),
            "frame_of_peak": int(g["frame_index"].iloc[peak]),
            "n_gap_edges": int((g["gap_in"] > 0).sum()),
            "max_gap_used": int(g["gap_in"].max()),
            "starts_in_merge": bool(g["in_merge"].iloc[0]),
            "starts_in_split": bool(g["in_split"].iloc[0]),
            "ends_in_merge": bool(g["in_merge"].iloc[-1]),
            "ends_in_split": bool(g["in_split"].iloc[-1]),
            "truncated_start": bool(pos[0] == 0),
            "truncated_end": bool(pos[-1] == last_pos),
            "n_far_side_transits": int(tr),
            # THE PRE-REGISTERED STATISTIC, AND IT IS VACUOUS (defect D26):
            # a transit is DEFINED as a far-side run inside one track, so
            # every track that has one survived it by construction and this
            # column is True wherever it is defined.  It is kept, unchanged,
            # because the pre-registration names it and a measurement is not
            # deleted for being inconvenient -- it is reported as vacuous.
            "survived_transit": bool(tr > 0),
            "n_far_side_entries": int(n_ent),
            "n_far_side_returns": int(n_ret),
            "ends_on_far_side": bool(len(g) and not bool(
                g["near_side"].to_numpy()[-1])),
            "starts_on_far_side": bool(len(g) and not bool(
                g["near_side"].to_numpy()[0])),
            "n_near_side_nodes": n_near, "n_far_side_nodes": n_far,
        }
        for col in extra_mean:
            if col in g.columns:
                v = pd.to_numeric(g[col], errors="coerce").to_numpy(dtype=float)
                row[f"{col}_mean"] = (float(np.nanmean(v))
                                      if np.isfinite(v).any() else np.nan)
        rows.append(row)

    cols = list(TRACK_COLUMNS) + [f"{c}_mean" for c in extra_mean]
    return pd.DataFrame(rows, columns=cols)
