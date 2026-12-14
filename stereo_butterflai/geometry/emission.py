"""Emission angle to each observer, and which observer owns each pixel.

This module produces the covariate the whole project turns on.  Hazard H1 --
the observer-locked m = 3 brightness systematic, amplitude ~44% of the real
Carrington-fixed structure and rotating in the Carrington frame at exactly the
Carrington rate -- can only be regressed against emission angle, and W3 is the
gate where that regression decides whether Headline B survives.

THE FORMULA IS EXACT AT FINITE DISTANCE, DELIBERATELY.  For an observer at
Carrington ``(L_o, B_o)`` and heliocentric distance ``D`` in SOLAR RADII, and
a surface point at ``(lon, lat)``:

    rho = sin(lat) sin(B_o) + cos(lat) cos(B_o) cos(lon - L_o)   # cos(heliocentric angle)
    mu  = (D rho - 1) / sqrt(D^2 + 1 - 2 D rho)                  # cos(emission angle)
    visible  <=>  mu > 0  <=>  rho > 1/D

The familiar shortcut ``mu = rho`` is the infinite-distance limit.  It puts
the limb at a heliocentric angle of 90 deg where it actually sits at 89.73 deg
at 1 AU -- and STEREO-A and B are at ~0.956 and ~1.043 AU, so the correction
DIFFERS BETWEEN OBSERVERS.  That is precisely where it matters: at the seams,
where two observers' claims are compared and a 0.03 deg asymmetry decides
which one wins.

TWO WINNER RULES, BECAUSE THE COMPOSITOR'S IS NOT KNOWN TO BE EITHER.  The
JHU/APL routine joins winner-takes-all "by apparent distance from disk
centre".  Because A and B sit at different distances their apparent disk radii
differ, so *apparent distance in arcsec*, *heliocentric angle* and *mu* select
different owners in a band around each seam.  Both candidate rules are
computed and the MEASURED seams adjudicate (see :mod:`.seams`); guessing is
the documented failure mode in another guise.

Longitude differences go through :func:`grid.lon_delta`, never raw
subtraction -- the seam at 0/360 is otherwise 360 deg wide.
"""

from __future__ import annotations

from typing import Any, Mapping, Sequence

import numpy as np

from .. import grid
from .ephemeris import AU_IN_SOLAR_RADII

__all__ = ["NOBODY", "OBSERVER_CODE", "CODE_OBSERVER", "cos_heliocentric",
           "mu_from_rho", "mu_map", "stack_mu", "winner_map", "nearest_mu",
           "mu_and_winner", "apparent_radius_fraction"]

#: Winner-map code for "no observer sees this pixel".  Not a fourth observer:
#: the ramp-in and two-observer eras have longitudes nobody images, and so do
#: the three one-observer frames (defects D14, D15).
NOBODY = 0

OBSERVER_CODE: dict[str, int] = {"Earth": 1, "STEREO-A": 2, "STEREO-B": 3}
CODE_OBSERVER: dict[int, str] = {v: k for k, v in OBSERVER_CODE.items()}
CODE_OBSERVER[NOBODY] = "nobody"


def cos_heliocentric(lon_obs: float, lat_obs: float, *,
                     lon: np.ndarray | None = None,
                     lat: np.ndarray | None = None) -> np.ndarray:
    """``cos`` of the heliocentric angle from the sub-observer point.

    Defaults to the full 0.4 deg working grid, shape ``(450, 900)``.
    """
    lon = grid.working_lon() if lon is None else np.asarray(lon, dtype=float)
    lat = grid.working_lat() if lat is None else np.asarray(lat, dtype=float)
    dlon = np.radians(grid.lon_delta(lon[None, :], lon_obs))
    la = np.radians(lat[:, None])
    lo = np.radians(float(lat_obs))
    return np.sin(la) * np.sin(lo) + np.cos(la) * np.cos(lo) * np.cos(dlon)


def mu_from_rho(rho: np.ndarray, r_au: float) -> np.ndarray:
    """Exact ``cos(emission angle)`` from ``cos(heliocentric angle)``."""
    d = float(r_au) * AU_IN_SOLAR_RADII
    denom = np.sqrt(d * d + 1.0 - 2.0 * d * rho)
    return (d * rho - 1.0) / denom


def mu_map(lon_obs: float, lat_obs: float, r_au: float, **kw: Any) -> np.ndarray:
    """``cos(emission angle)`` to one observer, on the working grid.

    Negative behind the limb; clip at 0 only when you mean to.  NaN in,
    NaN out, so a missing observer (STEREO-B after 2014-10-01) propagates
    rather than quietly becoming a visible hemisphere at longitude 0.
    """
    if not np.isfinite([lon_obs, lat_obs, r_au]).all():
        shape = (len(kw.get("lat", grid.working_lat())),
                 len(kw.get("lon", grid.working_lon())))
        return np.full(shape, np.nan, dtype="float32")
    return mu_from_rho(cos_heliocentric(lon_obs, lat_obs, **kw), r_au).astype("float32")


def stack_mu(states: Mapping[str, Sequence[float]], **kw: Any) -> dict[str, np.ndarray]:
    """``{observer: mu map}`` for ``{observer: (lon, lat, r_au)}``."""
    return {name: mu_map(*vals, **kw) for name, vals in states.items()}


def apparent_radius_fraction(rho: np.ndarray, r_au: float) -> np.ndarray:
    """Apparent distance from disk centre, as a fraction of the apparent radius.

    The second candidate for the compositor's "apparent distance from disk
    centre" rule.  In the plane of the sky a surface point at heliocentric
    angle ``theta`` is ``sin(theta)`` solar radii from the centre of the disk,
    and the disk's own apparent radius is 1 solar radius -- so as a FRACTION
    this is just ``sin(theta)`` and is distance-independent, whereas the same
    quantity in arcsec is not.  Behind the limb it is set to ``inf`` so an
    unseen pixel never wins.
    """
    rho = np.asarray(rho, dtype=float)
    out = np.sqrt(np.clip(1.0 - rho * rho, 0.0, None))
    return np.where(mu_from_rho(rho, r_au) > 0, out, np.inf)


def winner_map(states: Mapping[str, Sequence[float]], *, rule: str = "mu",
               **kw: Any) -> np.ndarray:
    """Which observer owns each pixel, as :data:`OBSERVER_CODE` / :data:`NOBODY`.

    ``rule='mu'``   -- argmax of the exact emission-angle cosine.
    ``rule='rho'``  -- argmin of the heliocentric angle (equivalently argmax
                       rho), the distance-independent reading of the
                       compositor's documented rule.

    They differ only in a narrow band around each seam, which is exactly the
    band :mod:`.seams` measures.
    """
    if rule not in ("mu", "rho"):
        raise ValueError(f"rule must be 'mu' or 'rho', not {rule!r}")
    names = [n for n in states if n in OBSERVER_CODE]
    if not names:
        raise ValueError("no known observers in states")
    shape = (len(kw.get("lat", grid.working_lat())),
             len(kw.get("lon", grid.working_lon())))
    best = np.full(shape, -np.inf, dtype=float)
    code = np.full(shape, NOBODY, dtype="uint8")
    for name in names:
        lon_o, lat_o, r = states[name]
        if not np.isfinite([lon_o, lat_o, r]).all():
            continue
        rho = cos_heliocentric(lon_o, lat_o, **kw)
        mu = mu_from_rho(rho, r)
        score = np.where(mu > 0, mu if rule == "mu" else rho, -np.inf)
        take = score > best
        best = np.where(take, score, best)
        code = np.where(take, OBSERVER_CODE[name], code).astype("uint8")
    return code


def nearest_mu(states: Mapping[str, Sequence[float]], **kw: Any) -> np.ndarray:
    """The best ``mu`` any observer achieves at each pixel.

    This is the H1 covariate: emission angle to the observer that actually
    contributes the pixel.  Where nobody sees the pixel it is NaN, not 0 --
    "unobserved" and "seen edge-on" are different statements and conflating
    them is how an unobserved wedge becomes a region with no detections and a
    coverage mask that says everything is fine (defect D15).
    """
    shape = (len(kw.get("lat", grid.working_lat())),
             len(kw.get("lon", grid.working_lon())))
    best = np.full(shape, -np.inf, dtype=float)
    any_ok = np.zeros(shape, dtype=bool)
    for name, (lon_o, lat_o, r) in states.items():
        if name not in OBSERVER_CODE or not np.isfinite([lon_o, lat_o, r]).all():
            continue
        mu = mu_from_rho(cos_heliocentric(lon_o, lat_o, **kw), r)
        best = np.maximum(best, mu)
        any_ok |= mu > 0
    return np.where(any_ok, best, np.nan).astype("float32")


def mu_and_winner(states: Mapping[str, Sequence[float]], *, rule: str = "mu",
                  **kw: Any) -> tuple[np.ndarray, np.ndarray]:
    """:func:`nearest_mu` and :func:`winner_map` in ONE pass over the grid.

    Calling the two separately evaluates ``cos_heliocentric`` twice per
    observer -- six full-grid trigonometric passes where three will do.  That
    is invisible on one frame and is half the cost of building the 2928-frame
    geometry cube, so the combined form exists and the pipeline uses it.  The
    two outputs are bitwise what the separate functions return, which
    ``tests/test_geometry.py`` asserts.
    """
    if rule not in ("mu", "rho"):
        raise ValueError(f"rule must be 'mu' or 'rho', not {rule!r}")
    shape = (len(kw.get("lat", grid.working_lat())),
             len(kw.get("lon", grid.working_lon())))
    best_mu = np.full(shape, -np.inf, dtype=float)
    best_score = np.full(shape, -np.inf, dtype=float)
    code = np.full(shape, NOBODY, dtype="uint8")
    any_ok = np.zeros(shape, dtype=bool)
    for name, (lon_o, lat_o, r) in states.items():
        if name not in OBSERVER_CODE or not np.isfinite([lon_o, lat_o, r]).all():
            continue
        rho = cos_heliocentric(lon_o, lat_o, **kw)
        mu = mu_from_rho(rho, r)
        best_mu = np.maximum(best_mu, mu)
        any_ok |= mu > 0
        score = np.where(mu > 0, mu if rule == "mu" else rho, -np.inf)
        take = score > best_score
        best_score = np.where(take, score, best_score)
        code = np.where(take, OBSERVER_CODE[name], code).astype("uint8")
    return np.where(any_ok, best_mu, np.nan).astype("float32"), code
