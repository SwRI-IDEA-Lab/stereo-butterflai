"""Per-object measurements, for the detections W5, W6 and W9 will consume.

``detect.baseline.object_table`` gives a centroid and an area, which is all
W3's gate needed: the gate counts objects per longitude bin and nothing more.
A catalogue needs more, and each column here exists because a named, later
workstream cannot be written without it:

``mu_centroid``, ``winner_centroid``
    W6's mitigation 1 and W9's selection function.  The emission angle to the
    WINNING observer is the geometry that matters, and it is not the same as
    distance from the sub-Earth point: a far-side object at STEREO-A disk
    centre is seen under better geometry than a near-side object at Earth's
    limb.  Conditioning on the wrong one is OUTLINE section 6's named failure
    mode, so the right one is carried per object rather than recomputed later
    from a centroid and a guess.

``eps_extrapolated_frac``
    What fraction of the object sits where epsilon was HELD FLAT rather than
    fitted (W3 decision D3).  W9 can weight or exclude those without W4 having
    destroyed them, which is the whole reason the flag exists.

``straddles_seam``
    Whether the object crosses Carrington longitude 0/360.  Not bookkeeping:
    OUTLINE section 4 records that longitude wrap-around is unaddressed across
    the entire literature -- Illarionov et al. 2020 tested constant, mean and
    reflection padding and chose constant, never circular, with a receptive
    field spanning ~50 degrees of longitude.  How many real objects that
    choice would split is a measurement this project can make and they could
    not, so it is a column and a figure.

``peak_contrast``, ``mean_contrast``, ``bbox_*``
    W5's association and W6's sunspot-likelihood score, which is fitted on
    area, peak and integrated intensity, compactness and latitude.

EVERY LONGITUDE HERE IS CIRCULAR.  The centroid comes from
``object_table``'s circular mean; the bounding box is measured on the DOUBLED
array and reported as a start longitude plus an extent, because an object
straddling the seam has no meaningful ``lon_min``.
"""

from __future__ import annotations

import numpy as np

from .. import grid

__all__ = ["measure", "COLUMNS"]

#: Column order of :func:`measure`'s output, which is also the catalogue's.
COLUMNS = (
    "lon", "lat", "area_deg2",
    "lon_start", "lon_extent_deg", "lat_min", "lat_max",
    "n_pixels", "peak_contrast", "mean_contrast",
    "mu_centroid", "winner_centroid", "mu_mean",
    "eps_extrapolated_frac", "coverage_frac", "straddles_seam",
)


def _circular_extent(cols: np.ndarray, nlon: int) -> tuple[float, float, bool]:
    """``(start_lon, extent_deg, straddles)`` for a set of column indices.

    The largest GAP between occupied columns, read circularly, is the part the
    object does not occupy; the object therefore starts where that gap ends.
    This is exact for any object smaller than the full circumference and needs
    no doubling, so it is an independent second opinion on the doubling the
    detector itself uses -- which is why ``verify_w4.py`` recomputes
    ``straddles_seam`` this way and compares.
    """
    uniq = np.unique(cols)
    if uniq.size == 0:
        return float("nan"), float("nan"), False
    if uniq.size == 1:
        d = 360.0 / nlon
        return float(grid.working_lon()[uniq[0]]), d, False

    gaps = np.diff(uniq)
    wrap_gap = (uniq[0] + nlon) - uniq[-1]
    biggest = int(np.argmax(gaps))
    if wrap_gap >= gaps[biggest]:
        # The unoccupied run crosses the seam, so the object does NOT.
        start_idx, span = int(uniq[0]), int(uniq[-1] - uniq[0]) + 1
        straddles = False
    else:
        start_idx = int(uniq[biggest + 1])
        span = int((uniq[biggest] + nlon) - start_idx) + 1
        straddles = True
    lon = grid.working_lon()
    return float(lon[start_idx]), float(span) * (360.0 / nlon), straddles


def measure(labels: np.ndarray, areas: list[float], *,
            contrast: np.ndarray, mu: np.ndarray, winner: np.ndarray,
            eps_extrapolated: np.ndarray | None = None,
            coverage: np.ndarray | None = None) -> dict[str, np.ndarray]:
    """Per-object attributes for one frame.

    ``labels`` and ``areas`` are :func:`detect.baseline.detect`'s output, so
    labels are already undoubled and 1-based and the area floor is applied.
    """
    from .baseline import object_table

    base = object_table(labels, areas)
    n = len(areas)
    lat_ax, lon_ax = grid.working_lat(), grid.working_lon()
    nlon = grid.WORKING_NLON

    out: dict[str, np.ndarray] = {
        "lon": base["lon"], "lat": base["lat"], "area_deg2": base["area_deg2"],
    }
    for k in ("lon_start", "lon_extent_deg", "lat_min", "lat_max",
              "peak_contrast", "mean_contrast", "mu_centroid", "mu_mean",
              "eps_extrapolated_frac", "coverage_frac"):
        out[k] = np.full(n, np.nan)
    out["n_pixels"] = np.zeros(n, dtype=int)
    out["winner_centroid"] = np.zeros(n, dtype="uint8")
    out["straddles_seam"] = np.zeros(n, dtype=bool)

    for i in range(1, n + 1):
        m = labels == i
        if not m.any():
            continue
        k = i - 1
        rows, cols = np.nonzero(m)
        out["n_pixels"][k] = int(rows.size)
        out["lat_min"][k] = float(lat_ax[rows.min()])
        out["lat_max"][k] = float(lat_ax[rows.max()])
        start, extent, strad = _circular_extent(cols, nlon)
        out["lon_start"][k] = start
        out["lon_extent_deg"][k] = extent
        out["straddles_seam"][k] = strad

        vals = contrast[m]
        finite = np.isfinite(vals)
        if finite.any():
            out["peak_contrast"][k] = float(np.nanmax(vals))
            out["mean_contrast"][k] = float(np.nanmean(vals))
        mv = mu[m]
        if np.isfinite(mv).any():
            out["mu_mean"][k] = float(np.nanmean(mv))
        if eps_extrapolated is not None:
            out["eps_extrapolated_frac"][k] = float(np.mean(eps_extrapolated[m]))
        if coverage is not None:
            out["coverage_frac"][k] = float(np.mean(coverage[m] > 0))

        # The centroid's own geometry, read at the nearest grid cell to the
        # CIRCULAR-mean centroid -- not at the mean of mu, which would average
        # across a limb and mean nothing.
        r = int(np.argmin(np.abs(lat_ax - base["lat"][k])))
        c = int(np.argmin(np.abs(grid.lon_delta(lon_ax, base["lon"][k]))))
        out["mu_centroid"][k] = float(mu[r, c])
        out["winner_centroid"][k] = np.uint8(winner[r, c])

    return {k: out[k] for k in COLUMNS}
