"""The lineage graph: nodes are detections, edges are associations.

OUTLINE section 4: *"association is already measured as easy; **lineage is the
work**."*  This module is that work.  Hazard H3 -- merge/split ambiguity -- is
the documented dominant failure mode of every EUV detector, and OUTLINE
section 6 names it as a way this project fails: *"merge/split ambiguity swamps
the lineage, so survival across far-side passage is a statement about the
tracker rather than the Sun."*

THE GRAPH IS THE PRODUCT.  Not the tracks.  Tracks are **views** of the graph,
computed in :mod:`.tracks` under an identity policy that is itself a
pre-registered, reported covariate.  No production solar tracker stores a
lineage graph except SPoCA, whose split/merge rule, overlap threshold and
rotation model are all unpublished; DeForest et al.'s own authors warn that
lifetimes from such tracking "should be considered weak" and depend strongly
on the code.  Storing the graph is what turns that warning into something a
reader can check instead of trust.

WHAT IS STORED IS MEASUREMENTS; WHAT IS DERIVED IS LABELS.  Every edge carries
``inter_deg2``, both area shares and the IoU.  ``kind`` is then a function of
those numbers and ``merge_split_min_fraction``.  Anyone who disagrees with the
classification can recompute it from the stored columns without re-running
association -- which is the difference between a pre-registration and a
black box.

THE RULES, each from a pre-registered constant:

* **mutual maximum overlap** (``tracker.rule``) -- a parent and a child are a
  continuation only if each is the other's largest overlap.  DeForest et
  al. (2007).
* **merge** -- a child with two or more parents each supplying at least
  ``merge_split_min_fraction`` of the child's area.
* **split** -- a parent with two or more children each taking at least that
  fraction of the parent's area.  The two tests are asymmetric on purpose: a
  small region absorbed by a large one is not the same event as a large one
  breaking in half, and one threshold applied to one ratio cannot tell them
  apart.
* **gap** -- an unmatched parent, looked ahead up to ``max_gap_frames``, its
  footprint rolled by the drift its OWN latitude predicts under the
  pre-registered law.  This is the only place the rotation law touches
  anything (``tracker.predict_for == 'gap_closing_only'``), because
  frame-to-frame drift is at most one working pixel.
* **birth** / **death** -- what is left over, as node attributes rather than
  edges, since an event with one endpoint is not an edge.

A GAP IS NOT A FREE RECONNECTION.  A gap edge may only claim a child that no
earlier frame has claimed, and only the best such child, so bridging can never
duplicate a region or steal one from a live track.  The horizon is reported
across ``gap_ladder`` precisely because a longer horizon buys survival: a
tracker allowed to bridge a week could manufacture Headline A on its own.
"""

from __future__ import annotations

from typing import Callable, Iterable

import numpy as np
import pandas as pd

from . import associate, rotation

__all__ = ["EDGE_COLUMNS", "NODE_COLUMNS", "classify", "build_lineage"]

#: One row per association.  ``gap_frames`` is 0 for a consecutive-frame edge.
EDGE_COLUMNS = (
    "frame_from", "frame_to", "pos_from", "pos_to", "gap_frames", "dt_hours",
    "label_from", "label_to",
    "inter_deg2", "area_parent", "area_child",
    "frac_of_parent", "frac_of_child", "iou",
    "mutual", "n_parents", "n_children", "kind",
)

#: One row per detection, with what the graph says about it.
NODE_COLUMNS = (
    "frame_index", "pos", "label", "lon", "lat", "area_deg2",
    "in_degree", "out_degree", "is_birth", "is_death",
    "in_merge", "in_split",
)


def classify(n_parents: np.ndarray, n_children: np.ndarray,
             gap_frames: np.ndarray) -> np.ndarray:
    """Edge kind from the degrees, as a pure function of stored columns.

    Precedence puts ``gap`` last rather than first: a bridged edge that also
    lands in a merge is a merge that happened across a gap, and calling it
    merely a gap would hide the ambiguity under the bookkeeping.
    """
    n_parents = np.asarray(n_parents)
    n_children = np.asarray(n_children)
    kind = np.full(n_parents.shape, "continue", dtype=object)
    kind[n_children >= 2] = "split"
    kind[n_parents >= 2] = "merge"
    kind[(n_parents >= 2) & (n_children >= 2)] = "merge_split"
    gapped = np.asarray(gap_frames) > 0
    kind[gapped & (kind == "continue")] = "gap"
    return kind


def _centroids(labels: np.ndarray, n: int, weights: np.ndarray
               ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Circular-mean ``(lon, lat)`` and area per label, as the detector does.

    Repeats ``detect.baseline.object_table``'s circular mean deliberately
    rather than importing it: this one works from the label cube and is the
    INDEPENDENT recomputation ``verify_w5.py`` compares against the
    catalogue's own ``lon``/``lat``.  Two routes to the same number is the
    point; a single shared helper would make the check vacuous.
    """
    lat_ax, lon_ax = grid_lat(), grid_lon()
    lon = np.full(n + 1, np.nan)
    lat = np.full(n + 1, np.nan)
    area = associate.label_areas(labels, weights)
    if area.size < n + 1:
        area = np.pad(area, (0, n + 1 - area.size))
    for i in range(1, n + 1):
        m = labels == i
        if not m.any():
            continue
        rows, cols = np.nonzero(m)
        wts = weights[m]
        lat[i] = float(np.average(lat_ax[rows], weights=wts))
        ang = np.radians(lon_ax[cols])
        lon[i] = float(np.degrees(np.arctan2(
            np.average(np.sin(ang), weights=wts),
            np.average(np.cos(ang), weights=wts))) % 360.0)
    return lon, lat, area


def grid_lat() -> np.ndarray:
    from .. import grid
    return grid.working_lat()


def grid_lon() -> np.ndarray:
    from .. import grid
    return grid.working_lon()


def build_lineage(load_labels: Callable[[int], np.ndarray],
                  frames: pd.DataFrame, *,
                  law: str,
                  max_gap_frames: int,
                  min_fraction: float,
                  positions: Iterable[int] | None = None,
                  progress: Callable[[int], None] | None = None,
                  ) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Build the edge and node tables for ONE track set.

    ``load_labels(pos)`` returns the undoubled label array for the science
    frame at sequence position ``pos``; ``frames`` carries ``frame_index`` and
    ``t_obs`` in that same order.  Keeping the loader a callable is what lets
    the same code run against a zarr cube, against a freshly detected frame in
    a test, and against the synthetic fixture.

    Returns ``(edges, nodes)``.  Nothing here knows what a track is.
    """
    frames = frames.reset_index(drop=True)
    pos_list = list(range(len(frames))) if positions is None else list(positions)
    t = pd.to_datetime(frames["t_obs"], utc=True).to_numpy()
    fidx = frames["frame_index"].to_numpy()
    w = associate.cell_weights()

    window: dict[int, dict] = {}        # pos -> labels, lon, lat, area, n
    kept: dict[int, dict] = {}          # pos -> centroids only, never evicted
    claimed_child: dict[int, set[int]] = {}
    matched_parent: dict[int, set[int]] = {}
    edges: list[dict] = []

    def load(pos: int) -> dict:
        """Read a frame at most ONCE.

        The label arrays are evicted behind the gap window to bound memory,
        but the per-object centroids are kept for the whole run: they are a
        few floats per object, and re-reading 2446 chunks from zarr a second
        time to rebuild the node table would double this stage's I/O for
        eighteen track sets.
        """
        if pos not in window:
            lab = np.asarray(load_labels(pos))
            n = int(lab.max())
            lon, lat, area = _centroids(lab, n, w)
            window[pos] = {"labels": lab, "n": n, "lon": lon, "lat": lat,
                           "area": area}
            kept[pos] = {"n": n, "lon": lon, "lat": lat, "area": area}
            claimed_child.setdefault(pos, set())
            matched_parent.setdefault(pos, set())
        return window[pos]

    def evict(before: int) -> None:
        for p in [p for p in window if p < before]:
            window.pop(p, None)

    for k, pos in enumerate(pos_list):
        cur = load(pos)

        # ---- consecutive-frame association (no prediction; drift here is at
        # most one working pixel, which is why `predict_for` forbids it) -----
        if k > 0:
            prev_pos = pos_list[k - 1]
            prev = load(prev_pos)
            tbl = associate.overlap_table(prev["labels"], cur["labels"], w)
            if len(tbl):
                tbl = _mark_mutual(tbl)
                keep = tbl[(tbl.frac_of_parent >= min_fraction)
                           | (tbl.frac_of_child >= min_fraction)
                           | tbl.mutual].copy()
                if len(keep):
                    keep["n_parents"] = keep.groupby("child")["child"].transform("size")
                    keep["n_children"] = keep.groupby("parent")["parent"].transform("size")
                    dt_h = (t[pos] - t[prev_pos]) / np.timedelta64(1, "h")
                    for r in keep.itertuples(index=False):
                        edges.append(_edge_row(
                            fidx, prev_pos, pos, 0, float(dt_h), r))
                    matched_parent[prev_pos] |= set(keep["parent"].astype(int))
                    claimed_child[pos] |= set(keep["child"].astype(int))

        # ---- gap closing, oldest first so a shorter bridge always wins -----
        for g in range(1, int(max_gap_frames) + 1):
            j = k - 1 - g
            if j < 0:
                continue
            src_pos = pos_list[j]
            src = window.get(src_pos)
            if src is None:
                continue
            # `area > 0` filters out labels that hold no pixels.  Detection
            # never produces one, but a clipped frame does, and such a label
            # has a NaN centroid -- which would reach `predict_shift_cells`
            # and make the gap shift NaN.  See `_node_table`.
            open_parents = [i for i in range(1, src["n"] + 1)
                            if i not in matched_parent[src_pos]
                            and src["area"][i] > 0.0]
            free_children = [i for i in range(1, cur["n"] + 1)
                             if i not in claimed_child[pos]
                             and cur["area"][i] > 0.0]
            if not open_parents or not free_children:
                continue
            dt_days = (t[pos] - t[src_pos]) / np.timedelta64(1, "D")
            dt_h = dt_days * 24.0
            cand = []
            free = set(free_children)
            for p in open_parents:
                shift = int(rotation.predict_shift_cells(
                    src["lat"][p], float(dt_days), law))
                ov = associate.shifted_label_overlaps(
                    src["labels"] == p, cur["labels"], shift, w)
                if not len(ov):
                    continue
                ov = ov[ov["child"].isin(free)]
                if not len(ov):
                    continue
                best = ov.loc[ov["inter_deg2"].idxmax()].copy()
                best["parent"] = p
                cand.append(best)
            # Greedy by overlap: the strongest bridge claims its child first,
            # and a child can be claimed once.  A child already taken by a
            # live track is never available here, so bridging cannot steal.
            for best in sorted(cand, key=lambda r: -float(r["inter_deg2"])):
                c = int(best["child"])
                p = int(best["parent"])
                if c not in free or p in matched_parent[src_pos]:
                    continue
                free.discard(c)
                row = best.copy()
                row["mutual"] = True
                row["n_parents"] = 1
                row["n_children"] = 1
                edges.append(_edge_row(fidx, src_pos, pos, g, float(dt_h),
                                       row, namedtuple_like=False))
                matched_parent[src_pos].add(p)
                claimed_child[pos].add(c)

        evict(pos_list[max(0, k - int(max_gap_frames) - 1)])
        if progress is not None:
            progress(k)

    e = pd.DataFrame(edges, columns=list(EDGE_COLUMNS)) if edges else \
        pd.DataFrame({c: [] for c in EDGE_COLUMNS})
    if len(e):
        e["kind"] = classify(e["n_parents"].to_numpy(),
                             e["n_children"].to_numpy(),
                             e["gap_frames"].to_numpy())

    nodes = _node_table(kept, frames, pos_list, e)
    return e, nodes


def _mark_mutual(tbl: pd.DataFrame) -> pd.DataFrame:
    """Flag the edges where each endpoint is the other's largest overlap."""
    best_child = tbl.loc[tbl.groupby("parent")["inter_deg2"].idxmax(),
                         ["parent", "child"]]
    best_parent = tbl.loc[tbl.groupby("child")["inter_deg2"].idxmax(),
                          ["parent", "child"]]
    a = set(map(tuple, best_child.to_numpy()))
    b = set(map(tuple, best_parent.to_numpy()))
    both = a & b
    out = tbl.copy()
    out["mutual"] = [(int(p), int(c)) in both
                     for p, c in zip(out["parent"], out["child"])]
    return out


def _edge_row(fidx, pos_from, pos_to, gap, dt_h, r, namedtuple_like=True):
    get = (lambda k: getattr(r, k)) if namedtuple_like else (lambda k: r[k])
    return {
        "frame_from": int(fidx[pos_from]), "frame_to": int(fidx[pos_to]),
        "pos_from": int(pos_from), "pos_to": int(pos_to),
        "gap_frames": int(gap), "dt_hours": float(dt_h),
        "label_from": int(get("parent")), "label_to": int(get("child")),
        "inter_deg2": float(get("inter_deg2")),
        "area_parent": float(get("area_parent")),
        "area_child": float(get("area_child")),
        "frac_of_parent": float(get("frac_of_parent")),
        "frac_of_child": float(get("frac_of_child")),
        "iou": float(get("iou")), "mutual": bool(get("mutual")),
        "n_parents": int(get("n_parents")), "n_children": int(get("n_children")),
        "kind": "",
    }


def _node_table(kept, frames, pos_list, edges) -> pd.DataFrame:
    """Every detection, with its degree and its birth/death status.

    Built from the centroids cached during the association pass, so no frame
    is read twice.
    """
    rows = []
    in_deg: dict[tuple[int, int], int] = {}
    out_deg: dict[tuple[int, int], int] = {}
    in_merge: set[tuple[int, int]] = set()
    in_split: set[tuple[int, int]] = set()
    if len(edges):
        for r in edges.itertuples(index=False):
            out_deg[(r.pos_from, r.label_from)] = out_deg.get(
                (r.pos_from, r.label_from), 0) + 1
            in_deg[(r.pos_to, r.label_to)] = in_deg.get(
                (r.pos_to, r.label_to), 0) + 1
            if r.kind in ("merge", "merge_split"):
                in_merge.add((r.pos_to, r.label_to))
                in_merge.add((r.pos_from, r.label_from))
            if r.kind in ("split", "merge_split"):
                in_split.add((r.pos_from, r.label_from))
                in_split.add((r.pos_to, r.label_to))

    fidx = frames["frame_index"].to_numpy()
    for pos in pos_list:
        c = kept[pos]
        n, lon, lat, area = c["n"], c["lon"], c["lat"], c["area"]
        for i in range(1, n + 1):
            # AN EMPTY LABEL IS NOT AN OBJECT.  `baseline.detect` numbers its
            # output 1..n with no gaps, so this never fires on a detected
            # frame -- but a CLIPPED frame (the near-side-blinded control
            # zeroes the far side) leaves holes in the numbering, and a
            # phantom node with NaN centroid and zero area can overlap
            # nothing, so it becomes a single-node track of its own.  Left
            # in, it inflated the blinded control to a median of 25
            # identities per region, which measured the hole and not the
            # blinding.
            if not (area[i] > 0.0):
                continue
            key = (pos, i)
            rows.append({
                "frame_index": int(fidx[pos]), "pos": int(pos), "label": i,
                "lon": float(lon[i]), "lat": float(lat[i]),
                "area_deg2": float(area[i]),
                "in_degree": int(in_deg.get(key, 0)),
                "out_degree": int(out_deg.get(key, 0)),
                "is_birth": in_deg.get(key, 0) == 0,
                "is_death": out_deg.get(key, 0) == 0,
                "in_merge": key in in_merge,
                "in_split": key in in_split,
            })
    return pd.DataFrame(rows, columns=list(NODE_COLUMNS))
