"""Saddles, basins and persistence inside one detected object.

**Diagnostic support, not a detector.**  Nothing here thresholds, splits or
labels anything.  It answers one question about a footprint that already
exists: *given two points inside this object, how deep is the valley between
them, and how significant are the two peaks they belong to?*

WHY PERSISTENCE AND NOT ``h``-MAXIMA.  ``pipelines/probe_fragmentation.py``
measured what a plain h-maxima watershed does to this data and it is a trap:
at ``h = 0.5`` it reports blending 0.0000 while keeping **23% of the detected
area** and collapsing recall to 0.1475.  A fixed ``h`` is an absolute depth
imposed from outside.  Persistence measures each maximum against **its own
saddle**, so a bright pair of cores and a faint pair are judged on the same
footing, and the quantity has a meaning that survives being reported.

THE ONE SWEEP.  Everything here comes from a single pass over the object's
pixels in **descending** order, with union-find:

* a pixel with no brighter neighbour starts a component and **is** a local
  maximum;
* a pixel joining one component is absorbed by it;
* a pixel joining two or more components is a **saddle**: the younger
  components (the elder rule -- younger means the lower birth value) die
  there, and their persistence is ``birth - saddle``;
* the first level at which two seeds land in the same component is the
  **bottleneck** between them -- the highest threshold at which they are still
  one object, which is exactly the level a hysteresis split would have to go
  below to separate them.

That is three products from one pass, which is why the public entry point is
:func:`analyse` and not three functions that each re-sort the pixels.

WRAPPING, AND WHY THIS DOES NOT DOUBLE (defect D12).  D12's rule -- double,
then morphology, then label, then undouble -- exists because
``scipy.ndimage``'s ``binary_erosion`` treats outside-the-array as background,
so the seam is destroyed *before* labelling sees it.  That failure mode is
specific to neighbourhood operators with a border value.  This module walks
neighbours explicitly, so the correct and exact wrap handling is modular
indexing on the longitude axis, ``col = (col + dc) % nlon`` -- no doubling, no
border, and no second copy of the array to keep consistent.
``tests/test_topology_and_png.py`` puts a two-peaked object across the 0/360
seam and asserts the saddle is found.

CONNECTIVITY matches the detector, which is what makes the answer about *this*
object rather than about a differently-connected one: ``detect.baseline.detect``
labels with ``scipy.ndimage.label``'s default structure, which is
**4-connected**.  Morphology there uses a 3x3 square, but morphology is not
what decides whether two pixels are the same object.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np

__all__ = ["Analysis", "analyse", "bottleneck", "percentile_of"]

#: 4-connected, to match ``scipy.ndimage.label``'s default and therefore the
#: detector's own idea of "connected".  8 is offered for a robustness check.
_OFFSETS = {
    4: ((-1, 0), (1, 0), (0, -1), (0, 1)),
    8: ((-1, -1), (-1, 0), (-1, 1), (0, -1),
        (0, 1), (1, -1), (1, 0), (1, 1)),
}


class Analysis:
    """What one descending sweep over one object found.

    Attributes
    ----------
    owner : dict[int, int]
        Seed id -> flat index of the local maximum whose basin it fell into.
        This is the seed's *owning peak*: the representative of the component
        the seed joined at the moment it was added, which is the watershed
        basin it belongs to.
    bottleneck : dict[tuple[int, int], float]
        ``(i, j)`` with ``i < j`` -> the field value at which seeds ``i`` and
        ``j`` first became connected.  NaN if they never did.
    maxima : list[dict]
        One row per local maximum: ``peak`` (flat index), ``value``,
        ``death`` (the saddle it died at, NaN for the survivor) and
        ``persistence``.
    """

    __slots__ = ("owner", "bottleneck", "maxima", "n_pixels")

    def __init__(self, owner, bottleneck, maxima, n_pixels):
        self.owner = owner
        self.bottleneck = bottleneck
        self.maxima = maxima
        self.n_pixels = n_pixels

    def pair(self, i: int, j: int, field: np.ndarray) -> dict[str, float]:
        """The pair statistics for two seeds, reported BOTH ways.

        ``bottleneck_seed`` is measured between the seed pixels themselves and
        ``bottleneck_peak`` between the maxima they belong to.  They differ
        whenever a seed sits off its own peak -- a KMAS group position is a
        sunspot centroid, not an EUV maximum -- and the peak-to-peak number is
        the one that means "how separable are these two structures".  The
        seed-to-seed number is kept because it is the one a reader would
        compute first, and seeing both is how they learn the difference.
        """
        a, b = (i, j) if i < j else (j, i)
        flat = field.ravel()
        pa, pb = self.owner.get(i), self.owner.get(j)
        out = {
            "bottleneck_seed": self.bottleneck.get((a, b), np.nan),
            "peak_a_value": float(flat[pa]) if pa is not None else np.nan,
            "peak_b_value": float(flat[pb]) if pb is not None else np.nan,
            "same_peak": bool(pa is not None and pa == pb),
        }
        if pa is None or pb is None or pa == pb:
            # Same basin: there is no saddle BETWEEN them, and reporting one
            # would be inventing a separation.  Persistence is 0 by
            # definition, not missing.
            out["bottleneck_peak"] = (float(flat[pa])
                                      if pa is not None and pa == pb
                                      else np.nan)
            out["persistence"] = 0.0 if out["same_peak"] else np.nan
            return out
        by_peak = {m["peak"]: m for m in self.maxima}
        out["bottleneck_peak"] = _peak_bottleneck(by_peak, pa, pb)
        out["persistence"] = (min(out["peak_a_value"], out["peak_b_value"])
                              - out["bottleneck_peak"])
        return out


def _peak_bottleneck(by_peak: dict, pa: int, pb: int) -> float:
    """The level at which two peaks' components merged.

    Recorded during the sweep as ``merge_with`` chains, so this is a lookup
    rather than a second pass.
    """
    # Walk the elder chain from each peak, collecting (ancestor -> level).
    def chain(p):
        out, cur, lvl = {}, p, np.inf
        while cur is not None:
            out[cur] = lvl
            m = by_peak.get(cur)
            if m is None or m.get("merged_into") is None:
                break
            lvl = min(lvl, m["death"])
            cur = m["merged_into"]
        return out

    ca, cb = chain(pa), chain(pb)
    common = set(ca) & set(cb)
    if not common:
        return float("nan")
    # The first shared ancestor: the one reachable at the highest level.
    return float(max(min(ca[c], cb[c]) for c in common))


def analyse(field: np.ndarray, mask: np.ndarray,
            seeds: Sequence[tuple[int, int]] | None = None, *,
            connectivity: int = 4, wrap: bool = True) -> Analysis:
    """One descending union-find sweep over ``mask``.

    Parameters
    ----------
    field : ndarray
        ``(nlat, nlon)``.  Any monotone rescaling of it gives the same
        topology, which is what makes the PNG channels comparable at all
        (see ``io/png_map.py``) -- but NOT the same persistence *magnitudes*.
    mask : ndarray of bool
        The object's footprint.  Pixels outside it are not visited, so the
        answer is about this object and not about its neighbours.
    seeds : sequence of (row, col), optional
        Points to track.  Their order is their seed id.
    connectivity : {4, 8}
    wrap : bool
        Wrap the longitude axis by modular indexing.  See the module
        docstring: this is exact here, and doubling is not needed.

    NaN pixels are never visited.  A NaN inside a footprint means no data
    (hard rule 10), and treating it as zero would manufacture a saddle exactly
    where the instrument stopped looking.
    """
    if connectivity not in _OFFSETS:
        raise ValueError(f"connectivity must be 4 or 8, not {connectivity!r}")
    nlat, nlon = field.shape[-2:]
    m = np.asarray(mask, dtype=bool) & np.isfinite(field)
    flat_field = field.ravel()

    idx = np.flatnonzero(m.ravel())
    if idx.size == 0:
        return Analysis({}, {}, [], 0)
    vals = flat_field[idx]
    order = idx[np.argsort(-vals, kind="stable")]

    # rank[flat] = position in the descending order, -1 if unvisited/not yet.
    rank = np.full(nlat * nlon, -1, dtype=np.int64)

    parent: dict[int, int] = {}

    def find(x: int) -> int:
        root = x
        while parent[root] != root:
            root = parent[root]
        while parent[x] != root:          # path compression
            parent[x], x = root, parent[x]
        return root

    # Per-root state.
    rep: dict[int, int] = {}              # root -> its elder peak flat index
    seed_of: dict[int, list[int]] = {}    # root -> seed ids in it
    maxima: dict[int, dict] = {}          # peak flat index -> record

    # pixel -> EVERY seed on it, not the last one.  Two seeds can share a
    # pixel at 0.4 deg/px -- a control point drawn inside a small footprint
    # lands on its own group often enough to matter -- and a dict of single
    # ids drops the earlier seed silently: no owner, no bottleneck, a NaN
    # that reads as "these two never connected" when in fact they are the
    # same pixel.  Wrong in the reassuring direction, which is D30's shape.
    seed_at: dict[int, list[int]] = {}
    if seeds:
        for sid, (r, c) in enumerate(seeds):
            seed_at.setdefault(int(r) * nlon + int(c), []).append(sid)

    owner: dict[int, int] = {}
    bott: dict[tuple[int, int], float] = {}
    offs = _OFFSETS[connectivity]

    for pos, p in enumerate(order):
        v = float(flat_field[p])
        r0, c0 = divmod(int(p), nlon)

        neigh_roots = []
        for dr, dc in offs:
            r, c = r0 + dr, c0 + dc
            if r < 0 or r >= nlat:
                continue
            if wrap:
                c %= nlon
            elif c < 0 or c >= nlon:
                continue
            q = r * nlon + c
            if rank[q] >= 0:
                nr = find(q)
                if nr not in neigh_roots:
                    neigh_roots.append(nr)

        parent[int(p)] = int(p)
        rank[p] = pos

        if not neigh_roots:
            # A local maximum: nothing brighter touches it.
            root = int(p)
            rep[root] = int(p)
            seed_of[root] = []
            maxima[int(p)] = {"peak": int(p), "value": v, "death": np.nan,
                              "persistence": np.nan, "merged_into": None}
        else:
            root = neigh_roots[0]
            parent[int(p)] = root
            for other in neigh_roots[1:]:
                a, b = find(root), find(other)
                if a == b:
                    continue
                # Elder rule: the component whose peak is higher survives.
                ea, eb = rep[a], rep[b]
                if flat_field[ea] >= flat_field[eb]:
                    elder, younger = a, b
                else:
                    elder, younger = b, a
                # Every cross pair of seeds becomes connected AT THIS LEVEL.
                sa, sb = seed_of[elder], seed_of[younger]
                for i in sa:
                    for j in sb:
                        key = (i, j) if i < j else (j, i)
                        bott.setdefault(key, v)
                yp = rep[younger]
                maxima[yp]["death"] = v
                maxima[yp]["persistence"] = float(flat_field[yp]) - v
                maxima[yp]["merged_into"] = rep[elder]
                parent[younger] = elder
                seed_of[elder] = sa + sb
                seed_of.pop(younger, None)
                rep.pop(younger, None)
                root = elder
            root = find(root)

        if int(p) in seed_at:
            rt = find(root)
            for sid in seed_at[int(p)]:
                owner[sid] = rep[rt]
                # A seed arriving in a component that already holds seeds is
                # connected to each of them AT ITS OWN LEVEL -- the seed
                # pixel is itself the bottleneck.  Recording this here rather
                # than in the merge loop is the difference between measuring
                # the pair and losing it: the merges above happened before
                # this seed existed.  Seeds sharing THIS pixel are in that
                # list too by the time their turn comes, so a coincident pair
                # gets its own bottleneck at v, which is correct: there is no
                # ground between a pixel and itself.
                for other in seed_of[rt]:
                    key = (sid, other) if sid < other else (other, sid)
                    bott.setdefault(key, v)
                seed_of[rt].append(sid)

    # The global survivor never dies.  Its persistence is measured to the
    # lowest pixel in the footprint, which is the most it could ever have.
    lowest = float(np.nanmin(flat_field[order]))
    for rec in maxima.values():
        if rec["merged_into"] is None:
            rec["persistence"] = rec["value"] - lowest

    return Analysis(owner, bott, list(maxima.values()), int(idx.size))


def bottleneck(field: np.ndarray, mask: np.ndarray,
               a: tuple[int, int], b: tuple[int, int], **kw) -> float:
    """Convenience: the seed-to-seed bottleneck for a single pair."""
    res = analyse(field, mask, [a, b], **kw)
    return float(res.bottleneck.get((0, 1), np.nan))


def percentile_of(value: float, field: np.ndarray,
                  mask: np.ndarray | None = None) -> float:
    """Where ``value`` sits in this frame's own distribution, in percent.

    **The only form of a depth that transfers to the PNG channels.**  A
    byte-scaled 8-bit product preserves the ORDER of intensities and nothing
    about their spacing, so a persistence quoted in field units is
    incomparable across channels while a percentile is exactly comparable.
    ``io/png_map.py`` says the same thing from the other end.
    """
    x = field if mask is None else field[mask]
    x = x[np.isfinite(x)]
    if x.size == 0 or not np.isfinite(value):
        return float("nan")
    return float(100.0 * np.mean(x <= value))
