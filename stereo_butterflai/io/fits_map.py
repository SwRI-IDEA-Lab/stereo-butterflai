"""Read a native JHU/APL EUV synchronic map, ignoring its WCS.

THE WCS HEADER IS WRONG ON BOTH AXES (defect D1).  ``CTYPE1='CRLN-CEA'`` and
``CTYPE2='CRLT-CEA'`` with ``CDELT=0.1`` would span only +/-57.3 deg over 1801
px, which is impossible for a 180-degree map; and ``CRPIX1=1801, CRVAL1=0``
puts the longitude origin 180 deg away from where it actually is.  The
projection is plate carree mislabelled as CEA, with a wrong reference pixel.

This module therefore reads the data array and the header, VALIDATES THE SHAPE,
and takes its coordinates from :mod:`stereo_butterflai.grid`.  It never calls
``astropy.wcs``.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from .. import grid

__all__ = ["read_native", "wcs_is_known_bad", "quiet_sun_level", "nan_fraction",
           "longitude_gap_fraction"]


def read_native(path: str | Path) -> tuple[np.ndarray, dict[str, Any]]:
    """Read a native 3601 x 1801 map.  Returns ``(array, header_dict)``.

    Raises :class:`ValueError` if the shape is not the expected native shape,
    rather than silently reducing something else.
    """
    from astropy.io import fits

    with fits.open(path, memmap=False) as hdul:
        data = np.asarray(hdul[0].data, dtype=np.float32)
        header = dict(hdul[0].header)

    if data.shape != (grid.NATIVE_NLAT, grid.NATIVE_NLON):
        raise ValueError(
            f"{path}: expected native shape "
            f"({grid.NATIVE_NLAT}, {grid.NATIVE_NLON}), got {data.shape}"
        )
    return data, header


def wcs_is_known_bad(header: dict[str, Any]) -> bool:
    """True if the header carries the known-bad WCS cards (defect D1).

    Used by the test suite to assert that real files still carry the defect, so
    that if the archive is ever reprocessed with a correct WCS we find out by a
    failing test rather than by a silent 180-degree longitude shift.
    """
    return (
        str(header.get("CTYPE1", "")).strip() == "CRLN-CEA"
        and str(header.get("CTYPE2", "")).strip() == "CRLT-CEA"
        and float(header.get("CDELT2", 0)) == 0.1
        and int(header.get("NAXIS2", 0)) == 1801
    )


def _band(arr: np.ndarray, lat_limit: float) -> np.ndarray:
    """The ``|lat| <= lat_limit`` row mask, on whichever grid ``arr`` is on."""
    lat = (grid.working_lat() if arr.shape[-2] == grid.WORKING_NLAT
           else grid.native_lat())
    return np.abs(lat) <= lat_limit


def low_signal_floor(floor: float | None = None) -> float:
    """The configured no-data floor in DN/s (defect D15)."""
    if floor is not None:
        return float(floor)
    from ..config import load_config
    return float(load_config().preregistered.low_signal_floor)


def _mask_low(arr: np.ndarray, floor: float | None = None) -> np.ndarray:
    """Return ``arr`` with sub-floor pixels replaced by NaN.

    D15: a missing observer does not always arrive as NaN.  In two of the 2928
    harvested frames the compositor wrote the absent wedge as near-zero noise,
    running down to -8 DN/s, which every NaN-based guard reads as perfectly
    good data and which drags the quiet-Sun median down by up to 25%.  Every
    statistic that answers "what does this frame show" goes through here, so
    "no data" means NaN *or* below the floor, in one place.
    """
    f = low_signal_floor(floor)
    with np.errstate(invalid="ignore"):
        return np.where(arr < f, np.nan, arr)


def low_signal_fraction(arr: np.ndarray, lat_limit: float = 60.0,
                        floor: float | None = None) -> float:
    """Fraction of the ``|lat| <= lat_limit`` band that is finite but sub-floor.

    Zero on 2921 of the 2928 harvested frames; see ``low_signal_wedge_deg``
    for the two that matter.  Recorded as a covariate, never used as a cut.
    """
    f = low_signal_floor(floor)
    band = arr[..., _band(arr, lat_limit), :]
    with np.errstate(invalid="ignore"):
        low = np.isfinite(band) & (band < f)
    return float(low.mean())


def low_signal_wedge_deg(arr: np.ndarray, lat_limit: float = 60.0,
                         floor: float | None = None,
                         column_frac: float = 0.5) -> float:
    """Widest contiguous run of longitude, in degrees, that carries no signal.

    A column counts as dead when more than ``column_frac`` of its in-band
    pixels are FINITE AND sub-floor.  NaN is deliberately excluded: an honest
    NaN gap is what :func:`longitude_gap_fraction` already measures, and this
    function exists to find the dishonest kind, where a missing observer was
    written as near-zero noise.  Counting NaN here would make every ramp-in
    and two-observer frame -- which have a real far-side hole -- indistinguishable
    from the two frames that carry D15.  The run is measured **with wrap**
    (D12: the seam is not an edge), by scanning the doubled column mask.

    Measured over the whole harvest this separates two populations with
    nothing in between: two frames at 124.8 deg and 102.8 deg, and every other
    frame at 0.0 deg.  So the number this returns is a description, not a
    tuned score.
    """
    f = low_signal_floor(floor)
    band = arr[..., _band(arr, lat_limit), :]
    with np.errstate(invalid="ignore"):
        dead_px = np.isfinite(band) & (band < f)
    dead = dead_px.mean(axis=-2) > column_frac
    n = dead.size
    if not dead.any():
        return 0.0
    if dead.all():
        return float(n * grid.WORKING_D if arr.shape[-2] == grid.WORKING_NLAT
                     else n * grid.NATIVE_D)
    step = grid.WORKING_D if arr.shape[-2] == grid.WORKING_NLAT else grid.NATIVE_D
    best = cur = 0
    for v in np.concatenate([dead, dead]):      # doubled: the seam can wrap
        cur = cur + 1 if v else 0
        best = max(best, cur)
    return float(min(best, n) * step)


def quiet_sun_level(arr: np.ndarray, lat_limit: float | None = None) -> float:
    """Per-frame quiet-Sun median -- the ONLY admissible threshold reference.

    The quiet-Sun median falls 373 -> 215 DN/s between 2011 and 2020 and p99
    falls 1500 -> 645, part detector degradation and part the non-photospheric
    component of the emission (defect D4, hazard H2).  A fixed absolute
    threshold is therefore not usable across the series, and published work
    found the ideal 304 threshold drifts linearly with date with no
    corresponding trend in sunspot number.  All thresholds are multiples of
    this number.
    """
    if lat_limit is None:
        from ..config import load_config
        lat_limit = load_config().grid["analysis_lat_limit"]

    band = _band(arr, lat_limit)
    return float(np.nanmedian(_mask_low(arr[..., band, :])))


def nan_fraction(arr: np.ndarray) -> float:
    """Fraction of the map that is NaN.  NaN is the only no-coverage marker."""
    return float(np.isnan(arr).mean())


def longitude_gap_fraction(arr: np.ndarray, lat_limit: float = 45.0) -> float:
    """Fraction of Carrington longitude with no data within ``|lat| < lat_limit``.

    This is the quantity that defines the science window: 0.00% for
    2011-02 -> 2014-09, growing monotonically after STEREO-B is lost to ~48% by
    2023-24 as STEREO-A drifts back toward Earth.
    """
    band = _band(arr, lat_limit)
    return float(np.all(np.isnan(_mask_low(arr[..., band, :])), axis=-2).mean())
