"""Differential rotation, for PREDICTION inside the tracker and nothing else.

HARD RULE 7, and it is the one rule in this project with a named historical
failure behind it: *do not fit the rotation law to the data the longitude
statistic is then computed on.*  That is the 2003 error, and a 2025 review
states flatly that nest identification "is sensitive to the rotation rate
assumed".  So the law is pre-registered in ``preregistered.tracker`` and read
from there; nothing in this module fits anything.

**THIS MODULE MUST NEVER IMPORT** :mod:`stereo_butterflai.track.drift`.  W5
measures each track's own drift rate and reports it -- against this module's
pre-registered laws, as a result.  If a measured rate could reach
:func:`predict_lon`, the tracker would be predicting with a law fitted to the
very data whose longitude structure is the science, which is the 2003 error
wearing a tracker's clothes.  The separation is checked by reading the source
(``verify_w5.py``) and by a test, not by this paragraph.

WHERE THE LAW ACTUALLY BITES, MEASURED
--------------------------------------
In the Carrington frame a region drifts only by differential rotation.  Under
``howard`` that is ``+0.142 deg/day`` at the equator, ``-0.502`` at |lat| 30
and ``-1.046`` at |lat| 40.  Over one 12 h cadence step the largest of those
is **0.52 deg -- about ONE 0.4 deg working pixel**, so ordinary frame-to-frame
association needs no prediction at all and ``predict_for`` is pinned to
``gap_closing_only``.  Across one Carrington rotation the four pre-registered
laws disagree by **5.8 deg at the equator**, which is why the sensitivity is
worth reporting even though it is expected to be small.

THE FRAME CANCELS, AND THAT IS WHY IT IS SAFE TO PIN IT
-------------------------------------------------------
``preregistered.rotation_frame`` is ``sidereal``.  sunpy's synodic option just
subtracts a constant 0.9856 deg/day from the rate, and :func:`carrington_drift`
is a *difference* of two rates, so the synodic correction cancels exactly and
the drift is frame-invariant.  The frame is still pinned and checked, because
a reader who finds the two terms computed in different frames should see it
fail rather than see a 0.9856 deg/day error that looks like physics.

COEFFICIENTS ARE NOT TRANSCRIBED
--------------------------------
They come from :func:`sunpy.sun.models.differential_rotation` **by model
name** (conventions section 3), so there is nothing here to mistype, and
``tests/test_config_and_resources.py`` already pins the resulting deg/day
values.  The Carrington frame's own rate is taken as the ``rigid`` model of
that same function rather than as a separate constant, so the two cannot drift
apart: by construction ``carrington_drift(lat, "rigid") == 0`` exactly.
"""

from __future__ import annotations

import numpy as np

from .. import grid

__all__ = ["sidereal_rate", "carrington_rate", "carrington_drift",
           "predict_lon", "tracker_law", "available_laws"]


def _rate(lat_deg, model: str, frame_time: str = "sidereal") -> np.ndarray:
    """Rotation rate in deg/day at ``lat_deg``, from sunpy, by name.

    Evaluated as the change in longitude over exactly ONE day, so the value
    sunpy returns is always well inside a single revolution.  That matters:
    ``differential_rotation`` returns an ``astropy`` ``Longitude``, which wraps
    to [0, 360), and asking it for a multi-rotation duration directly would
    silently return the wrapped remainder.  Rate first, multiply after.
    """
    import astropy.units as u
    from sunpy.sun.models import differential_rotation

    lat = np.asarray(lat_deg, dtype=float)
    out = differential_rotation(1.0 * u.day, lat * u.deg,
                                model=model, frame_time=frame_time)
    return np.asarray(out.to_value(u.deg), dtype=float)


def available_laws() -> tuple[str, ...]:
    """The pre-registered laws, in config order.  Nothing else may be used."""
    from ..config import load_config
    return tuple(load_config().preregistered.rotation_laws)


def tracker_law() -> str:
    """The law the tracker predicts with: ``preregistered.tracker.rotation_law``.

    Read from the pre-registration, never defaulted at a call site, so the
    manifest's config hash is the evidence for which law produced a product.
    """
    from ..config import load_config
    cfg = load_config()
    trkr = cfg.preregistered.tracker
    if not trkr:
        raise RuntimeError(
            "preregistered.tracker is unset: the tracker has no pre-registered "
            "rotation law.  This is a pre-registration, not a default.")
    return str(trkr["rotation_law"])


def _frame() -> str:
    from ..config import load_config
    return str(load_config().preregistered.rotation_frame)


def _check(model: str) -> str:
    laws = available_laws()
    if model not in laws:
        raise ValueError(
            f"rotation law {model!r} is not pre-registered; "
            f"preregistered.rotation_laws is {list(laws)}.  Adding a law is a "
            "re-registration, not a call-site choice.")
    return model


def sidereal_rate(lat_deg, model: str | None = None) -> np.ndarray:
    """Sidereal rotation rate, deg/day, at one or many latitudes."""
    model = _check(model or tracker_law())
    return _rate(lat_deg, model, frame_time=_frame())


def carrington_rate() -> float:
    """The Carrington frame's own rate, deg/day.

    Taken as sunpy's ``rigid`` model rather than as a transcribed 14.1844, so
    it cannot drift from the law the ladder's own ``rigid`` entry means.
    """
    return float(_rate(0.0, "rigid", frame_time=_frame()))


def carrington_drift(lat_deg, model: str | None = None) -> np.ndarray:
    """Drift **in the Carrington frame**, deg/day.  Positive = prograde.

    This is the whole quantity the tracker cares about: a region fixed on the
    Sun does not sit still in Carrington longitude, it creeps at
    ``omega(lat) - omega_Carrington``.  Zero by construction for ``rigid``.
    """
    model = _check(model or tracker_law())
    return sidereal_rate(lat_deg, model) - carrington_rate()


def predict_lon(lon_deg, lat_deg, dt_days, model: str | None = None):
    """Where a feature at ``(lon, lat)`` should be ``dt_days`` later.

    Wrapped through :func:`grid.wrap_lon`, so a prediction that crosses
    Carrington 0/360 lands where it belongs instead of off the end of the map.
    """
    drift = carrington_drift(lat_deg, model)
    return grid.wrap_lon(np.asarray(lon_deg, dtype=float)
                         + drift * np.asarray(dt_days, dtype=float))


def predict_shift_cells(lat_deg, dt_days, model: str | None = None) -> np.ndarray:
    """The predicted drift as a whole number of working-grid columns.

    The label maps are integer arrays, so a gap-closing prediction is applied
    as ``np.roll`` by this many columns -- which wraps, and is therefore the
    seam-safe way to move a footprint.  Rounded, because a fractional roll of a
    label array is not defined and interpolating labels would invent objects.
    """
    drift = carrington_drift(lat_deg, model) * np.asarray(dt_days, dtype=float)
    return np.rint(drift / grid.WORKING_D).astype(int)
