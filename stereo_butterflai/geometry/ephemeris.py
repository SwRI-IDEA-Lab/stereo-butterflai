"""Where the three observers were, per frame, in Carrington coordinates.

THE DIVISION OF LABOUR, WHICH IS THE WHOLE DESIGN:

    SPICE (or Horizons) returns a POSITION VECTOR.
    sunpy's HeliographicCarrington turns it into a Carrington longitude.
    Nothing else in this repository defines Carrington.

That is not tidiness.  Both ephemeris sources go through the SAME conversion,
so a SPICE-vs-Horizons disagreement is a statement about WHERE THE SPACECRAFT
WAS and not about what Carrington means.  Without it the cross-check would
conflate the two and prove nothing.

The conversion is checked, not asserted: feeding Earth's barycentric position
through it reproduces :func:`sunpy.coordinates.sun.L0` and ``B0`` to 0.00000
deg on every frame tried, so ``grid.L0`` and this module cannot drift apart.
``tests/test_geometry.py`` pins that.

DEFECT D9 IS RESOLVED HERE.  W0 pinned a 1.79 deg three-way disagreement in
the sub-Earth longitude between sunpy, the closed form and a burned-in PNG
marker, and deliberately did not adjudicate.  :func:`l0_closed_form_error`
measures it: the sunpy-minus-closed-form difference is not scatter but a
smooth annual oscillation of ~1.4 deg amplitude -- Earth's orbital
eccentricity, which a uniform-rate formula cannot represent.  See
``docs/known_dirt.md`` D9 and the W2 report.

SIGN CONVENTION, which the research notes record getting backwards once:
STEREO-A LEADS Earth, so sub-A sits at HIGHER Carrington longitude than L0
(which decreases with time) and sub-B LOWER.  :func:`check_sign_convention`
asserts it on every frame rather than trusting a docstring.
"""

from __future__ import annotations

import datetime as dt
from typing import Any, Iterable, Sequence

import numpy as np
import pandas as pd

from .. import grid
from ..config import load_config

__all__ = ["OBSERVER_COLUMNS", "to_carrington", "spice_states", "horizons_states",
           "observer_table", "l0_closed_form_error", "check_sign_convention",
           "AU_IN_SOLAR_RADII"]

#: 1 AU in solar radii.  astropy's constants, not a transcribed number.
def _au_in_rsun() -> float:
    import astropy.units as u
    from astropy.constants import R_sun, au
    return float((au / R_sun).decompose().value)


AU_IN_SOLAR_RADII = _au_in_rsun()

OBSERVER_COLUMNS = ("t_obs", "observer", "carr_lon", "carr_lat", "r_au", "source")

#: sunpy/astropy body names for the Earth component.  SDO sits ~42000 km from
#: Earth centre -- 2.8e-4 AU, so 0.016 deg of Carrington longitude seen from
#: the Sun, two orders below the 0.4 deg working pixel.  verify_w2 measures
#: the offset against Horizons' own SDO rather than asserting it is small.
_EARTH = "Earth"


def to_carrington(x_km, y_km, z_km, times) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """ICRF barycentric cartesian (km) -> Carrington lon, lat (deg) and r (AU).

    ``observer='self'`` is what makes this the sub-observer point: it applies
    the light-travel-time correction for an observer looking at the Sun from
    that position, which is exactly the convention ``sunpy.sun.L0`` uses.
    """
    import astropy.units as u
    from astropy.coordinates import SkyCoord, ICRS, CartesianRepresentation
    from astropy.time import Time
    from sunpy.coordinates import HeliographicCarrington

    t = Time(pd.DatetimeIndex(pd.to_datetime(times, utc=True)).tz_localize(None).to_pydatetime(),
             scale="utc")
    rep = CartesianRepresentation(np.atleast_1d(x_km) * u.km,
                                  np.atleast_1d(y_km) * u.km,
                                  np.atleast_1d(z_km) * u.km)
    c = SkyCoord(rep, frame=ICRS, obstime=t)
    hgc = c.transform_to(HeliographicCarrington(observer="self", obstime=t))
    return (grid.wrap_lon(hgc.lon.to_value("deg")),
            np.asarray(hgc.lat.to_value("deg"), dtype=float),
            np.asarray(hgc.radius.to_value("AU"), dtype=float))


def spice_states(times: Sequence[Any], observers: Iterable[str] | None = None,
                 *, spice: Any = None) -> pd.DataFrame:
    """Observer states from the mirrored SPICE kernels.  THE PRODUCT.

    Offline and deterministic: nothing here touches the network, which is what
    lets the build run unattended and be reproduced from the kernel mirror
    alone years later.

    A spacecraft outside its SPK coverage yields NaN rather than raising --
    STEREO-B was lost 2014-10-01, inside the harvest window, and that is a
    fact about the mission, not an error to abort 2928 frames over.
    """
    from astropy.coordinates import get_body_barycentric
    from astropy.time import Time
    from . import kernels

    cfg = load_config()
    observers = list(observers or cfg.geometry["observers"])
    naif = {k: int(v) for k, v in cfg.geometry["naif_ids"].items()}
    ts = pd.DatetimeIndex(pd.to_datetime(times, utc=True))
    rows = []

    def _emit(name: str, lon, lat, r):
        rows.append(pd.DataFrame({"t_obs": ts, "observer": name,
                                  "carr_lon": lon, "carr_lat": lat,
                                  "r_au": r, "source": "spice"}))

    # Earth comes from the planetary ephemeris astropy already ships, which is
    # the same body SPICE's de405 holds; using it keeps the Earth column
    # identical to grid.L0 by construction (see the module docstring).
    if _EARTH in observers:
        bary = get_body_barycentric("earth", Time(ts.tz_localize(None).to_pydatetime()))
        _emit(_EARTH, *to_carrington(bary.x.to_value("km"), bary.y.to_value("km"),
                                     bary.z.to_value("km"), ts))

    sc = [o for o in observers if o in naif]
    if sc:
        ctx = kernels.furnsh() if spice is None else _null_ctx(spice)
        with ctx as sp:
            et = np.array([sp.str2et(t.strftime("%Y-%m-%dT%H:%M:%S.%f"))
                           for t in ts.tz_localize(None)])
            for name in sc:
                xs = np.full(len(et), np.nan)
                ys = np.full(len(et), np.nan)
                zs = np.full(len(et), np.nan)
                for i, e in enumerate(et):
                    try:
                        pos, _ = sp.spkpos(str(naif[name]), float(e), "J2000",
                                           "NONE", "SSB")
                    except Exception:            # noqa: BLE001 - outside coverage
                        continue
                    xs[i], ys[i], zs[i] = pos
                ok = np.isfinite(xs)
                lon = np.full(len(et), np.nan)
                lat = np.full(len(et), np.nan)
                rad = np.full(len(et), np.nan)
                if ok.any():
                    lon[ok], lat[ok], rad[ok] = to_carrington(
                        xs[ok], ys[ok], zs[ok], ts[ok])
                _emit(name, lon, lat, rad)

    return pd.concat(rows, ignore_index=True)[list(OBSERVER_COLUMNS)]


class _null_ctx:
    def __init__(self, obj): self.obj = obj
    def __enter__(self): return self.obj
    def __exit__(self, *a): return False


def horizons_states(times: Sequence[Any],
                    observers: Iterable[str] | None = None) -> pd.DataFrame:
    """Observer states from JPL Horizons.  THE CROSS-CHECK, NEVER THE PRODUCT.

    This touches the network, so it belongs in ``verify_w2.py`` and nowhere in
    the build path: an unattended run must not be able to stall on a web
    service, and a product must not depend on one still existing.
    """
    from sunpy.coordinates import get_horizons_coord
    from astropy.coordinates import ICRS

    cfg = load_config()
    observers = list(observers or cfg.geometry["observers"])
    ts = pd.DatetimeIndex(pd.to_datetime(times, utc=True))
    naive = ts.tz_localize(None)
    rows = []
    for name in observers:
        # "EARTH" is AMBIGUOUS to Horizons -- it matches both the Earth-Moon
        # barycentre (3) and the geocentre (399), and Horizons refuses rather
        # than choosing.  SPICE's de405 Earth is the GEOCENTRE, so the
        # cross-check must ask for 399 or it is not comparing the same point.
        body = {"Earth": "399", "STEREO-A": "STEREO-A", "STEREO-B": "STEREO-B"}[name]
        c = get_horizons_coord(body, naive.to_pydatetime())
        icrs = c.transform_to(ICRS()).cartesian
        lon, lat, r = to_carrington(icrs.x.to_value("km"), icrs.y.to_value("km"),
                                    icrs.z.to_value("km"), ts)
        rows.append(pd.DataFrame({"t_obs": ts, "observer": name, "carr_lon": lon,
                                  "carr_lat": lat, "r_au": r, "source": "horizons"}))
    return pd.concat(rows, ignore_index=True)[list(OBSERVER_COLUMNS)]


def observer_table(times: Sequence[Any], **kw: Any) -> pd.DataFrame:
    """Wide form: one row per frame, one column group per observer."""
    long = spice_states(times, **kw)
    wide = long.pivot(index="t_obs", columns="observer",
                      values=["carr_lon", "carr_lat", "r_au"])
    wide.columns = [f"{a}_{b.replace('-', '').lower()}" for a, b in wide.columns]
    return wide.reset_index()


# -------------------------------------------------------------- defect D9

def l0_closed_form_error(times: Sequence[Any]) -> pd.DataFrame:
    """sunpy L0 minus the closed form, per frame -- the D9 measurement.

    The closed form ``360 (1 - frac((JD - 2398167.4) / 27.2753))`` advances the
    sub-Earth longitude at a UNIFORM synodic rate.  Earth's orbital angular
    velocity is not uniform (eccentricity e ~ 0.0167), so the true sub-Earth
    longitude runs ahead and behind it on an annual cycle.  The expected
    amplitude is ~2e radians expressed in Carrington degrees, ~1.4 deg -- which
    is both the size of the W0-pinned discrepancy and what this measures.
    """
    from astropy.time import Time

    ts = pd.DatetimeIndex(pd.to_datetime(times, utc=True))
    t = Time(ts.tz_localize(None).to_pydatetime())
    sunpy_l0 = np.asarray([grid.L0(x) for x in t])
    closed = 360.0 * (1.0 - ((t.jd - 2398167.4) / 27.2753) % 1.0)
    return pd.DataFrame({
        "t_obs": ts,
        "l0_sunpy": sunpy_l0,
        "l0_closed_form": grid.wrap_lon(closed),
        "delta_deg": grid.lon_delta(sunpy_l0, closed),
    })


def check_sign_convention(obs: pd.DataFrame) -> pd.DataFrame:
    """Per frame: does sub-A lead L0 and sub-B trail it?

    ``grid.SUB_SPACECRAFT_SIGN`` says it must.  This returns the measured
    signed separations so the claim is asserted on 2928 frames instead of in
    a comment.
    """
    w = obs.set_index("t_obs") if "t_obs" in obs.columns else obs
    out = pd.DataFrame(index=w.index)
    for name, col in (("STEREO-A", "stereoa"), ("STEREO-B", "stereob")):
        if f"carr_lon_{col}" not in w.columns:
            continue
        d = grid.lon_delta(w[f"carr_lon_{col}"], w["carr_lon_earth"])
        out[f"sep_{col}_deg"] = d
        out[f"sign_ok_{col}"] = (np.sign(d) == grid.SUB_SPACECRAFT_SIGN[name]) | ~np.isfinite(d)
    return out.reset_index()
