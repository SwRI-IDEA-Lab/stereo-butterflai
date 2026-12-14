"""Native (0.1 deg/px) -> working (0.4 deg/px) reduction.

Full FITS resolution buys nothing at region scale: on the same frame and the
same threshold-and-morphology detector, object counts at 0.1 and 0.4 deg/px
agree to +/-1 and total areas to within ~8% at every rung of the threshold
ladder (research notes, own_data_measurements.md section 13).  Active regions
are tens of degrees across, far above either pixel scale.  Working at 0.4
deg/px is 16x cheaper in time and memory with no loss at object scale.

THE EDGE RULE, which needs stating because 3601 and 1801 are not divisible by 4:

  * drop native column 3600 -- it is the same physical meridian as column 0;
  * drop native row 1800 -- the +90 deg pole point;
  * block-mean 4x4 over rows 0..1799 and columns 0..3599.

That yields 900 x 450 cells centred at ``lon = 0.15 + 0.4 j`` and
``lat = -89.85 + 0.4 i``.  The grid is asymmetric by 0.1 deg in the topmost
polar cell.  This is deliberate and harmless: all science is ``|lat| < 60`` and
cos(lat) weighting drives the polar cells to ~zero weight regardless.
"""

from __future__ import annotations

import warnings

import numpy as np

from . import grid

__all__ = ["trim_native", "block_mean", "to_working", "coverage_count"]


def trim_native(arr: np.ndarray) -> np.ndarray:
    """Drop the duplicate meridian column and the +90 deg pole row."""
    if arr.shape[-2:] != (grid.NATIVE_NLAT, grid.NATIVE_NLON):
        raise ValueError(
            f"expected native shape (..., {grid.NATIVE_NLAT}, {grid.NATIVE_NLON}), "
            f"got {arr.shape}"
        )
    return arr[..., : grid.NATIVE_NLAT - 1, : grid.NATIVE_NLON - 1]


def block_mean(arr: np.ndarray, block: int = grid.BLOCK) -> np.ndarray:
    """NaN-aware ``block x block`` mean over the last two axes.

    NaN marks no-coverage in these maps, and it is the only such marker the
    FITS carry.  A cell is NaN only if every native pixel in it is NaN, so a
    coverage edge degrades gracefully instead of eating a whole 0.4 deg cell.
    """
    *lead, ny, nx = arr.shape
    if ny % block or nx % block:
        raise ValueError(f"shape ({ny}, {nx}) is not divisible by block={block}")
    shaped = arr.reshape(*lead, ny // block, block, nx // block, block)
    with warnings.catch_warnings():
        # An all-NaN cell is a legitimate no-coverage cell, not a problem.
        warnings.simplefilter("ignore", RuntimeWarning)
        out = np.nanmean(shaped, axis=(-3, -1))
    return out


def coverage_count(arr: np.ndarray, block: int = grid.BLOCK) -> np.ndarray:
    """How many of the ``block x block`` native pixels in each cell were finite.

    Returns ``uint8`` in ``0..block**2`` on the working grid, from the same
    trim-then-bin path as :func:`to_working`, so a cell is 0 exactly when
    :func:`to_working` gives NaN there.

    This is why it exists.  :func:`block_mean` is NaN-aware, so a working cell
    sitting on a coverage edge is the mean of however many native pixels were
    actually observed -- which is right, but it throws away *how many*.  At a
    seam or at the ramp-in era's longitude gap that number is the difference
    between a cell worth full weight and a cell worth a sixteenth of it, and
    W3's efficiency field needs it.  Recovering it later would mean re-reading
    76 GB of native FITS, so it is computed once, here, and stored.
    """
    finite = np.isfinite(trim_native(arr)).astype(np.uint8)
    *lead, ny, nx = finite.shape
    shaped = finite.reshape(*lead, ny // block, block, nx // block, block)
    return shaped.sum(axis=(-3, -1), dtype=np.uint16).astype(np.uint8)


def to_working(arr: np.ndarray, block: int = grid.BLOCK) -> np.ndarray:
    """Full native -> working reduction: trim, then NaN-aware block mean.

    Returns an array of shape ``(..., 450, 900)`` whose coordinates are
    :func:`grid.working_lat` and :func:`grid.working_lon`.
    """
    out = block_mean(trim_native(arr), block=block)
    if out.shape[-2:] != (grid.WORKING_NLAT, grid.WORKING_NLON):   # pragma: no cover
        raise AssertionError(f"reduction produced {out.shape[-2:]}")
    return out
