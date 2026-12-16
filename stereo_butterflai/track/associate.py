"""Footprint overlap between two frames: the raw material of every edge.

WHY FOOTPRINTS AND NOT CENTROIDS.  The canonical solar association rule is
mutual flux-weighted maximum overlap (DeForest et al. 2007), and OUTLINE
section 6(a) already rejected proximity in favour of containment for the KMAS
match: *does the group fall inside the footprint*, not *are the centroids
close*.  EUV plage is extended and irregular, so a centroid distance would
associate a small region with the near edge of a large neighbour.  The
catalogue carries centroids, boxes and areas but **not** pixel masks, which is
why W5 materialises label cubes first.

OVERLAP IS POINTWISE, SO IT IS WRAP-SAFE WITHOUT DOUBLING.  Defect D12's
"double first, then operate" rule exists for *neighbourhood* operations --
erosion, dilation, labelling -- where scipy treats outside-the-array as
background and eats the seam.  An intersection of two undoubled label arrays
is elementwise: cell (i, j) of frame A meets cell (i, j) of frame B, and the
seam is not special.  Doubling here would double the work and change nothing.

WHAT **DOES** HAVE TO WRAP is the gap-closing shift, which is
:func:`numpy.roll` along the longitude axis, and every longitude difference,
which goes through :func:`grid.lon_delta`.  Both are used below and neither is
open-coded anywhere.

AREA IS COS(LAT)-WEIGHTED deg^2, NEVER A PIXEL COUNT.  ``cell_area_deg2``
makes a working cell at |lat| 50 worth 0.64 of an equatorial one.  Counting
pixels instead would weight high-latitude regions down by a third -- on
exactly the axis (latitude) that W5's drift profile is reported against, and
in a project whose butterfly diagram is the point.  Pinned by
``preregistered.tracker.overlap_measure``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .. import grid

__all__ = ["cell_weights", "label_areas", "pair_overlaps", "overlap_table",
           "shifted_label_overlaps", "OVERLAP_COLUMNS"]

#: Columns of :func:`overlap_table`.  The MEASUREMENTS are stored; the event
#: labels are derived from them in :mod:`.lineage`, so a downstream reader can
#: recompute a different classification without re-running association.
OVERLAP_COLUMNS = ("parent", "child", "inter_deg2", "area_parent",
                   "area_child", "frac_of_parent", "frac_of_child", "iou")

_W: np.ndarray | None = None


def cell_weights() -> np.ndarray:
    """``(nlat, nlon)`` of cos(lat)-weighted cell areas in deg^2, cached."""
    global _W
    if _W is None:
        _W = np.broadcast_to(
            grid.cell_area_deg2(grid.working_lat())[:, None],
            (grid.WORKING_NLAT, grid.WORKING_NLON)).copy()
    return _W


def label_areas(labels: np.ndarray, weights: np.ndarray | None = None
                ) -> np.ndarray:
    """Area in deg^2 per label, indexed 0..labels.max() (index 0 is background).

    Computed from the label map rather than carried over from the catalogue on
    purpose: it makes the label cube self-describing, and it is the second
    opinion ``verify_w5.py`` compares against W4's own ``area_deg2``.
    """
    w = cell_weights() if weights is None else weights
    n = int(labels.max())
    return np.bincount(labels.ravel(), weights=w.ravel(), minlength=n + 1)


def pair_overlaps(a: np.ndarray, b: np.ndarray,
                  weights: np.ndarray | None = None
                  ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(parent_label, child_label, intersection_deg2)`` for every overlap.

    One pass with :func:`numpy.bincount` over a packed ``(a, b)`` key rather
    than a loop over label pairs: at ~25 objects a frame either is fast, but
    the loose end of the ladder reaches hundreds and the quadratic version is
    where that starts to hurt.
    """
    w = cell_weights() if weights is None else weights
    both = (a > 0) & (b > 0)
    if not both.any():
        e = np.empty(0, dtype=np.int64)
        return e, e, np.empty(0, dtype=float)
    av, bv = a[both].astype(np.int64), b[both].astype(np.int64)
    nb = int(b.max()) + 1
    key = av * nb + bv
    inter = np.bincount(key, weights=w[both])
    hit = np.nonzero(inter)[0]
    return hit // nb, hit % nb, inter[hit]


def overlap_table(a: np.ndarray, b: np.ndarray,
                  weights: np.ndarray | None = None) -> pd.DataFrame:
    """Every overlapping (parent, child) pair with its four shares.

    ``frac_of_parent`` and ``frac_of_child`` are kept separately because a
    merge and a split are asymmetric questions.  A small region absorbed by a
    large one has ``frac_of_parent`` near 1 and ``frac_of_child`` near 0; the
    pre-registered ``merge_split_min_fraction`` is applied to whichever of the
    two the event in question is about, and both are on disk so that choice is
    auditable rather than baked in.
    """
    w = cell_weights() if weights is None else weights
    par, chi, inter = pair_overlaps(a, b, w)
    ap, ac = label_areas(a, w), label_areas(b, w)
    if par.size == 0:
        return pd.DataFrame({c: np.empty(0, dtype=float)
                             for c in OVERLAP_COLUMNS})
    area_p, area_c = ap[par], ac[chi]
    union = area_p + area_c - inter
    return pd.DataFrame({
        "parent": par.astype("int64"), "child": chi.astype("int64"),
        "inter_deg2": inter,
        "area_parent": area_p, "area_child": area_c,
        "frac_of_parent": inter / area_p,
        "frac_of_child": inter / area_c,
        "iou": np.where(union > 0, inter / union, 0.0),
    })[list(OVERLAP_COLUMNS)]


def shifted_label_overlaps(mask: np.ndarray, labels_b: np.ndarray,
                           shift_cols: int,
                           weights: np.ndarray | None = None
                           ) -> pd.DataFrame:
    """Overlaps of ONE parent footprint, rolled in longitude, against a frame.

    Used only for gap closing, which is the only place the pre-registered
    rotation law is allowed to touch anything
    (``preregistered.tracker.predict_for == 'gap_closing_only'``).  The roll is
    :func:`numpy.roll` along the longitude axis, which wraps -- so a footprint
    predicted across Carrington 0/360 arrives at the other end of the map
    instead of falling off it.

    The shift is applied to the PARENT, not the child, because the prediction
    is "where would this region have got to", and the parent is the thing whose
    latitude the drift rate is read at.
    """
    w = cell_weights() if weights is None else weights
    moved = np.roll(mask, int(shift_cols), axis=-1)
    both = moved & (labels_b > 0)
    if not both.any():
        return pd.DataFrame({c: np.empty(0, dtype=float)
                             for c in OVERLAP_COLUMNS})
    lb = labels_b[both].astype(np.int64)
    inter = np.bincount(lb, weights=w[both])
    hit = np.nonzero(inter)[0]
    area_p = float(w[moved].sum())
    ac = label_areas(labels_b, w)
    area_c = ac[hit]
    union = area_p + area_c - inter[hit]
    return pd.DataFrame({
        "parent": np.zeros(hit.size, dtype="int64"),   # filled in by the caller
        "child": hit.astype("int64"),
        "inter_deg2": inter[hit],
        "area_parent": np.full(hit.size, area_p),
        "area_child": area_c,
        "frac_of_parent": inter[hit] / area_p,
        "frac_of_child": inter[hit] / area_c,
        "iou": np.where(union > 0, inter[hit] / union, 0.0),
    })[list(OVERLAP_COLUMNS)]
