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

    lat = (grid.working_lat() if arr.shape[-2] == grid.WORKING_NLAT
           else grid.native_lat())
    band = np.abs(lat) <= lat_limit
    return float(np.nanmedian(arr[..., band, :]))


def nan_fraction(arr: np.ndarray) -> float:
    """Fraction of the map that is NaN.  NaN is the only no-coverage marker."""
    return float(np.isnan(arr).mean())


def longitude_gap_fraction(arr: np.ndarray, lat_limit: float = 45.0) -> float:
    """Fraction of Carrington longitude with no data within ``|lat| < lat_limit``.

    This is the quantity that defines the science window: 0.00% for
    2011-02 -> 2014-09, growing monotonically after STEREO-B is lost to ~48% by
    2023-24 as STEREO-A drifts back toward Earth.
    """
    lat = (grid.working_lat() if arr.shape[-2] == grid.WORKING_NLAT
           else grid.native_lat())
    band = np.abs(lat) <= lat_limit
    return float(np.all(np.isnan(arr[..., band, :]), axis=-2).mean())
