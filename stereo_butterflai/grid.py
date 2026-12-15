"""Coordinate conventions for the JHU/APL EUV synchronic maps.

THIS MODULE IS NORMATIVE.  Every other module in this repository imports its
coordinates from here and defines none of its own.  If something elsewhere
disagrees with this file, the bug is elsewhere.

Three conventions are easy to get backwards and expensive to get wrong late:

1. The FITS WCS header is WRONG ON BOTH AXES (defect D1).  ``CTYPE='CRLN-CEA'``
   with ``CDELT=0.1`` would span only +/-57.3 deg over 1801 px, which is
   impossible for a 180-degree map.  Cross-correlating the FITS against the
   decoded PNG for the same timestamp on a common 1-degree grid gives
   correlation 0.843 for linear latitude against 0.12 for sin-latitude, and
   0.095 for a flipped latitude axis.  The mapping below is hard-coded and the
   header is never consulted.  Note also that the longitude origin is 180 deg
   away from what ``CRPIX1=1801, CRVAL1=0`` implies.

2. STEREO-A LEADS EARTH in orbit, so the sub-A point crossed Earth's central
   meridian in the past and therefore sits at HIGHER Carrington longitude than
   ``L0``, which decreases with time.  Sub-B sits at LOWER Carrington longitude.
   See :data:`SUB_SPACECRAFT_SIGN`.

3. LONGITUDE WRAPS.  Wrap-around is unaddressed across the entire published
   literature on this problem (Illarionov et al. 2020 tested constant, mean and
   reflection padding and chose constant, never circular, with a receptive field
   spanning ~50 deg of longitude).  Handling it correctly is a small genuine
   contribution of this project, so it is handled here, once, and reused --
   see :func:`double_longitude` and :func:`undouble_labels`.
"""

from __future__ import annotations

import numpy as np

__all__ = [
    "NATIVE_NLON", "NATIVE_NLAT", "NATIVE_D", "LAT_ZERO_ROW",
    "WORKING_NLON", "WORKING_NLAT", "WORKING_D", "BLOCK",
    "SUB_SPACECRAFT_SIGN", "GRID_VERSION",
    "native_lat", "native_lon", "working_lat", "working_lon",
    "wrap_lon", "lon_delta", "double_longitude", "undouble_labels",
    "cell_area_deg2", "deg2_to_uhem", "L0", "L0_closed_form",
]

# --------------------------------------------------------------------- native

NATIVE_NLON = 3601      # columns; col 3600 duplicates col 0 (same meridian)
NATIVE_NLAT = 1801      # rows;    row 0 = -90 deg, row 1800 = +90 deg
NATIVE_D = 0.1          # deg/px, both axes
LAT_ZERO_ROW = 900      # lat = (row - LAT_ZERO_ROW) * NATIVE_D

# -------------------------------------------------------------------- working

BLOCK = 4
WORKING_NLON = 900
WORKING_NLAT = 450
WORKING_D = 0.4

GRID_VERSION = "1"      # bump if any of the above changes; stamped into stores

#: STEREO-A leads Earth, so sub-A sits at HIGHER Carrington longitude than L0
#: (which decreases with time); sub-B sits LOWER.  Getting this backwards is
#: the documented failure mode -- the notes record doing it once already, when
#: a dot at lon 156.1 against L0 = 272.4 was first read as A and is in fact B.
SUB_SPACECRAFT_SIGN = {"STEREO-A": +1, "STEREO-B": -1, "SDO": 0, "Earth": 0}


def native_lat() -> np.ndarray:
    """Latitude of each native row, deg, -90 .. +90 inclusive (1801 values)."""
    return (np.arange(NATIVE_NLAT) - LAT_ZERO_ROW) * NATIVE_D


def native_lon() -> np.ndarray:
    """Carrington longitude of each native column, deg, 0 .. 360 (3601 values).

    The last value (360.0) is the same meridian as the first (0.0); see
    :func:`to_working` for how the duplicate is dropped.
    """
    return np.arange(NATIVE_NLON) * NATIVE_D


def working_lat() -> np.ndarray:
    """Cell-centre latitude of the 0.4 deg working grid, deg (450 values).

    Runs -89.85 .. +89.75.  The 0.1 deg asymmetry at the poles is deliberate:
    the native array has 1801 rows, which is not divisible by 4, so the +90 deg
    pole row is dropped before binning.  It is harmless because all science is
    ``|lat| < 60`` and cos(lat) weighting drives the polar cells to ~zero
    weight regardless.
    """
    rows = np.arange(WORKING_NLAT) * BLOCK
    return ((rows - LAT_ZERO_ROW) + (BLOCK - 1) / 2) * NATIVE_D


def working_lon() -> np.ndarray:
    """Cell-centre Carrington longitude of the working grid, deg (900 values).

    Runs 0.15 .. 359.75.
    """
    cols = np.arange(WORKING_NLON) * BLOCK
    return (cols + (BLOCK - 1) / 2) * NATIVE_D


# ------------------------------------------------------- world -> pixel index

def lon_index(lon):
    """Working-grid column holding Carrington longitude ``lon``, deg.

    Here rather than in a caller because hard rule 1 says coordinates live in
    one module.  A benchmark or cross-link that rolls its own
    ``int(lon / 0.4)`` is off by half a cell against ``working_lon()``, which
    is centre-based -- small enough to survive review and large enough to
    move a containment test at an object's edge.

    Wraps, so 359.9 and -0.1 both land in the last column rather than
    falling off the end.
    """
    col = np.floor(wrap_lon(lon) / WORKING_D).astype(np.int64)
    return np.clip(col, 0, WORKING_NLON - 1)


def lat_index(lat):
    """Working-grid row holding latitude ``lat``, deg.

    Clipped, not wrapped: latitude does not wrap, and a value outside
    +/-90 is a bug in the caller rather than a coordinate to fold.
    """
    first = working_lat()[0] - WORKING_D / 2.0           # lower edge, -90.05
    row = np.floor((np.asarray(lat, dtype=float) - first) / WORKING_D)
    return np.clip(row.astype(np.int64), 0, WORKING_NLAT - 1)


# ----------------------------------------------------------------- wrap-aware

def wrap_lon(lon):
    """Wrap longitude into ``[0, 360)``."""
    return np.mod(np.asarray(lon, dtype=float), 360.0)


def lon_delta(a, b):
    """Signed longitude separation ``a - b``, in ``(-180, +180]``.

    Use this instead of plain subtraction anywhere longitudes are compared --
    including every emission-angle, drift-rate and association calculation.
    """
    d = np.mod(np.asarray(a, dtype=float) - np.asarray(b, dtype=float), 360.0)
    return np.where(d > 180.0, d - 360.0, d)


def double_longitude(arr: np.ndarray) -> np.ndarray:
    """Tile an array twice along its last (longitude) axis.

    Connected-component labelling does not know that longitude wraps, so an
    object straddling the 0/360 seam is split into two.  Labelling the doubled
    array and then calling :func:`undouble_labels` recovers it as one object.

    ORDER MATTERS, AND GETTING IT WRONG IS SUBTLE.  Double FIRST, then run
    EVERY neighbourhood operation -- morphology, convolution, gradient,
    smoothing -- and only then label and undouble:

        doubled = double_longitude(mask)
        doubled = binary_opening(binary_closing(doubled, se), se)
        labels  = undouble_labels(label(doubled)[0], mask.shape[-1])

    Running morphology on the single-period array first silently breaks the
    seam: scipy's ``binary_erosion`` treats outside-the-array as background
    (``border_value=0``), so an opening eats the boundary columns and leaves a
    1-2 px gap at lon 0/360.  The object is then genuinely disconnected before
    labelling ever sees it, and no amount of wrap-aware labelling can recover
    it.  This was found by the W0 smoke test, which is why that test exists.
    """
    return np.concatenate([arr, arr], axis=-1)


def undouble_labels(labels: np.ndarray, nlon: int | None = None) -> np.ndarray:
    """Fold a label array from :func:`double_longitude` back to one period.

    Any two labels that describe the same physical object in the two copies are
    merged, and the result is relabelled 1..N with 0 as background.

    Parameters
    ----------
    labels : ndarray
        Integer label array of shape ``(..., 2 * nlon)``, 0 = background.
    nlon : int, optional
        Period in pixels.  Defaults to half the last axis.

    Returns
    -------
    ndarray
        Labels of shape ``(..., nlon)``, renumbered 1..N.
    """
    if nlon is None:
        nlon = labels.shape[-1] // 2
    left, right = labels[..., :nlon], labels[..., nlon:]

    # Union-find over label ids, joining a pixel's label in the two copies.
    parent: dict[int, int] = {}

    def find(x: int) -> int:
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x: int, y: int) -> None:
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[max(rx, ry)] = min(rx, ry)

    both = (left > 0) & (right > 0)
    for a, b in set(zip(left[both].tolist(), right[both].tolist())):
        union(a, b)

    folded = np.where(left > 0, left, right)
    roots = np.zeros_like(folded)
    for lab in np.unique(folded):
        if lab:
            roots[folded == lab] = find(int(lab))

    out = np.zeros_like(roots)
    for new, old in enumerate(sorted(set(roots[roots > 0].tolist())), start=1):
        out[roots == old] = new
    return out


# ----------------------------------------------------------------------- area

def cell_area_deg2(lat, dlon: float = WORKING_D, dlat: float = WORKING_D):
    """Area of one grid cell at latitude ``lat``, in square degrees.

    ``dlon * dlat * cos(lat)`` -- the weighting the project outline and the
    research notes specify, and the one the AR literature uses.

    Summed over the working grid this closes on the area of the sphere,
    ``SPHERE_DEG2 ~= 41252.96 deg^2``, to a RELATIVE 1.6e-6.  That residual is
    the finite-cell quadrature error of evaluating cos at the cell centre
    instead of integrating sin across the cell, which is O((dlat_rad)^2 / 24)
    = 2.0e-6 at dlat = 0.4 deg, plus the dropped pole row.  It is expected, it
    is five orders of magnitude below the ~8% area agreement this project
    actually needs, and it should NOT be "fixed" by silently switching to the
    exact form -- that would make our areas differ from the notes' measured
    numbers for no scientific gain.  Use :func:`cell_area_deg2_exact` if an
    exact spherical area is genuinely required.
    """
    return dlon * dlat * np.cos(np.radians(np.asarray(lat, dtype=float)))


def cell_area_deg2_exact(lat, dlon: float = WORKING_D, dlat: float = WORKING_D):
    """Exact spherical area of a grid cell centred at ``lat``, square degrees.

    ``dlon * (180/pi) * (sin(lat + dlat/2) - sin(lat - dlat/2))``.  Provided for
    completeness; :func:`cell_area_deg2` is the project default.
    """
    lat = np.radians(np.asarray(lat, dtype=float))
    half = np.radians(dlat) / 2.0
    return dlon * (180.0 / np.pi) * (np.sin(lat + half) - np.sin(lat - half))


#: Area of the full sphere in square degrees.
SPHERE_DEG2 = 4.0 * np.pi * (180.0 / np.pi) ** 2


def deg2_to_uhem(area_deg2):
    """Convert an area in square degrees to millionths of a hemisphere (uHem).

    One hemisphere is ``SPHERE_DEG2 / 2`` square degrees, so
    ``uHem = 1e6 * area_deg2 / (SPHERE_DEG2 / 2)``.  This is the unit the
    sunspot catalogues use (KMAS ``area_corr``), so every comparison in W8 and
    the catalogue columns in W7 go through here.
    """
    return 1e6 * np.asarray(area_deg2, dtype=float) / (SPHERE_DEG2 / 2.0)


# ------------------------------------------------------------------ ephemeris

def L0(t) -> float:
    """Sub-Earth Carrington longitude at time ``t``, deg.

    Primary source: :func:`sunpy.coordinates.sun.L0`.  Use this, not the closed
    form -- see :func:`L0_closed_form` and defect D9.
    """
    from astropy.time import Time
    from sunpy.coordinates.sun import L0 as _sunpy_L0
    return float(_sunpy_L0(Time(t)).to_value("deg"))


def L0_closed_form(t) -> float:
    """Sub-Earth Carrington longitude from the closed form, deg.

    ``360 * (1 - frac((JD - 2398167.4) / 27.2753))``.

    CROSS-CHECK ONLY.  On 2012-03-01T00:06:15 this gives 46.61 deg where
    :func:`L0` gives 47.57 and the burned-in PNG marker was read at 48.4 -- a
    ~1.8 deg spread across three sources (defect D9).  Resolving it is W2's
    job.  Until then, :func:`L0` is authoritative.
    """
    from astropy.time import Time
    jd = Time(t).jd
    return 360.0 * (1.0 - ((jd - 2398167.4) / 27.2753) % 1.0)
