"""The centre-to-limb stack: the quiet-Sun tracer binned in (mu, |lat|, winner).

WHY A STACK AND NOT A PER-FRAME FIT.  Measured on 120 science frames while
planning W3: a per-frame CLV estimate taken with the MEDIAN is non-monotone and
changes sign between frames -- one frame reads 1.03 -> 0.90 across mu, another
0.86 -> 1.38.  That is not noise.  Each mu bin is a geometric locus that at a
given instant samples a specific set of longitudes, and real active regions sit
at specific longitudes, so a single frame cannot separate "bright because it is
near the limb" from "bright because there is an active region there".

Two things fix it, and both are in this module:

1. **A low percentile, not the median.**  The tracer is the p10 of
   ``I / quiet_sun``, which tracks the quiet Sun inside each bin instead of the
   bin's mixture of quiet Sun and plage.  Over the same 120 frames the p10
   stack is monotone in mu and the three observers agree to 2-4%, where their
   per-frame curves disagree by 10-40%.
2. **A long baseline.**  Over the science window a given Carrington longitude
   is sampled at every mu, so averaging over rotations decouples the geometry
   from the solar structure.  That is the same reason W3 can re-derive hazard
   H1 where the 50-day scoping block could not.

THE STACK IS BINNED PER FRAME AND ASSEMBLED LATER, never accumulated in memory:
one shard per frame is what makes the stage resumable at frame granularity, so
a kill costs one frame (docs/conventions.md section 4).

No-data means NaN **or** sub-floor, via :func:`..io.fits_map._mask_low`
(hard rule 10), and pixels no observer sees (``winner == NOBODY``) are excluded
rather than counted as edge-on -- conflating the two is defect D15 in miniature.
"""

from __future__ import annotations

from typing import Any, Mapping, Sequence

import numpy as np

from .. import grid
from ..geometry.emission import CODE_OBSERVER, NOBODY
from ..io import fits_map

__all__ = ["bin_edges", "bin_centres", "frame_tracer", "stack_frames",
           "carrington_rotation", "FIELDS"]

#: Columns every shard and the assembled stack carry.
FIELDS = ("mu_bin", "lat_bin", "winner", "n_pixels")


def bin_edges(spec: Mapping[str, float]) -> np.ndarray:
    """Edges for a ``{lo, hi, width}`` config block, inclusive of ``hi``."""
    lo, hi, w = float(spec["lo"]), float(spec["hi"]), float(spec["width"])
    n = int(round((hi - lo) / w))
    if not np.isclose(lo + n * w, hi):
        raise ValueError(f"bin spec {dict(spec)} does not divide evenly")
    return lo + w * np.arange(n + 1)


def bin_centres(edges: np.ndarray) -> np.ndarray:
    return 0.5 * (edges[:-1] + edges[1:])


def carrington_rotation(t: Any) -> float:
    """Carrington rotation number for a timestamp, from sunpy.

    Imported lazily and taken by name rather than transcribed, the same policy
    the rotation laws follow (docs/conventions.md section 3): there is nothing
    here to mistype.
    """
    import pandas as pd
    from sunpy.coordinates.sun import carrington_rotation_number
    return float(carrington_rotation_number(pd.Timestamp(t).to_pydatetime()))


def frame_tracer(frame: np.ndarray, mu: np.ndarray, winner: np.ndarray,
                 quiet_sun: float, *,
                 mu_edges: np.ndarray, lat_edges: np.ndarray,
                 percentiles: Sequence[float],
                 floor: float | None = None,
                 lat: np.ndarray | None = None,
                 min_pixels: int = 1) -> dict[str, np.ndarray]:
    """Bin one frame's quiet-Sun tracer into (mu, |lat|, winner) cells.

    Returns flat arrays, one entry per populated cell: ``mu_bin``, ``lat_bin``
    and ``winner`` indices, ``n_pixels``, and one ``p{q}`` array per requested
    percentile of ``I / quiet_sun`` inside the cell.

    ``quiet_sun`` is the frame's own pre-registered reference
    (``io.fits_map.quiet_sun_level``, already a column of the frame manifest).
    Normalising by it here is what removes hazard H2's 401 -> 346 DN/s drift
    before the shape in mu is ever looked at, so the stack measures the CURVE
    and not the secular decline.
    """
    if quiet_sun is None or not np.isfinite(quiet_sun) or quiet_sun <= 0:
        raise ValueError(f"quiet_sun must be finite and positive, got {quiet_sun!r}")
    lat = grid.working_lat() if lat is None else np.asarray(lat, dtype=float)
    if frame.shape != mu.shape or frame.shape != winner.shape:
        raise ValueError("frame, mu and winner must share a shape")

    # No-data is NaN OR sub-floor, in one place (hard rule 10).
    vals = fits_map._mask_low(np.asarray(frame, dtype="float64"), floor) / float(quiet_sun)
    alat = np.abs(lat)[:, None] * np.ones((1, frame.shape[1]))

    mi = np.digitize(mu, mu_edges) - 1
    li = np.digitize(alat, lat_edges) - 1
    ok = (
        np.isfinite(vals)
        & np.isfinite(mu)
        & (winner != NOBODY)
        & (mi >= 0) & (mi < len(mu_edges) - 1)
        & (li >= 0) & (li < len(lat_edges) - 1)
    )
    if not ok.any():
        empty = np.zeros(0, dtype="int32")
        out: dict[str, np.ndarray] = {"mu_bin": empty, "lat_bin": empty,
                                      "winner": empty.astype("uint8"),
                                      "n_pixels": empty}
        for q in percentiles:
            out[f"p{int(q)}"] = np.zeros(0, dtype="float64")
        return out

    nlat_b = len(lat_edges) - 1
    code = ((mi[ok] * nlat_b) + li[ok]) * 4 + winner[ok].astype("int64")
    v = vals[ok]

    order = np.argsort(code, kind="stable")
    code, v = code[order], v[order]
    starts = np.flatnonzero(np.r_[True, code[1:] != code[:-1]])
    counts = np.diff(np.r_[starts, code.size])
    keep = counts >= int(min_pixels)

    codes = code[starts][keep]
    out = {
        "mu_bin": (codes // 4 // nlat_b).astype("int32"),
        "lat_bin": (codes // 4 % nlat_b).astype("int32"),
        "winner": (codes % 4).astype("uint8"),
        "n_pixels": counts[keep].astype("int64"),
    }
    groups = np.split(v, starts[1:])
    groups = [g for g, k in zip(groups, keep) if k]
    for q in percentiles:
        out[f"p{int(q)}"] = np.array([np.percentile(g, q) for g in groups],
                                     dtype="float64")
    return out


def stack_frames(shards: Sequence[Any], *, percentiles: Sequence[float],
                 min_frames: int = 1, min_pixels: int = 1):
    """Assemble per-frame shards into the stacked CLV table.

    Each cell's stacked tracer is the MEDIAN OVER FRAMES of that cell's
    per-frame percentile -- a median of percentiles, not a percentile of the
    pooled pixels.  The difference matters: pooling would let the frames that
    happen to populate a cell most heavily dominate it, and which frames those
    are is set by the observer configuration, which drifts secularly across the
    window (the worst-viewed longitude's mu runs 0.012 -> 0.447 -> 0.126 from
    2011Q1 to 2012Q3 to 2014Q3).  Pooling would therefore alias that drift into
    the curve's shape.  One frame, one vote.

    ``n_frames`` is carried on every row so a cell supported by a handful of
    frames can be excluded from the fit rather than silently trusted; this is
    what sets the fit-domain edge (preregistered.clv_extrapolation).
    """
    import pandas as pd

    df = pd.concat([s for s in shards if len(s)], ignore_index=True) if len(shards) else None
    if df is None or not len(df):
        raise ValueError("no shards to stack")

    cols = [f"p{int(q)}" for q in percentiles]
    g = df.groupby(["mu_bin", "lat_bin", "winner"], sort=True)
    out = g.agg(
        n_frames=("frame_index", "nunique"),
        n_pixels=("n_pixels", "sum"),
        rotation_lo=("rotation", "min"),
        rotation_hi=("rotation", "max"),
        **{c: (c, "median") for c in cols},
        **{f"{c}_std": (c, "std") for c in cols},
    ).reset_index()
    out["observer"] = out["winner"].map(CODE_OBSERVER)
    # Every populated cell is KEPT; the fit domain is a flag, not a filter, so
    # the stack stays inspectable where epsilon is held flat instead of fitted.
    out["in_fit_domain"] = ((out.n_frames >= int(min_frames))
                            & (out.n_pixels >= int(min_pixels)))
    return out.reset_index(drop=True)
