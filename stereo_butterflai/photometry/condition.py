"""Apply epsilon: the conditioned contrast, which is what W4 detects on.

    C(lat, lon, t) = I(lat, lon, t) / ( quiet_sun(t) * epsilon(mu, lat) )

C is dimensionless and sits at ~1 in the quiet Sun at EVERY emission angle and
EVERY epoch.  Two separate drifts are removed by the two factors, and keeping
them separate is deliberate:

* ``quiet_sun(t)`` removes hazard H2 / defect D4 -- the quiet-Sun median falls
  401 -> 346 DN/s across the science window, so a fixed absolute threshold
  would drift by 14% on its own.  This is the per-frame reference W0
  pre-registered and W1 already stored in the frame manifest.
* ``epsilon(mu, lat)`` removes hazard H1 -- the observer-locked limb
  brightening, which rotates in the Carrington frame at the Carrington rate and
  is therefore the systematic that can imitate an active longitude.

Because epsilon is normalised to 1 at disk centre, C is "the brightness this
pixel would have had at disk centre", so the PRE-REGISTERED POLICY carries over
unchanged: a rung is still a multiple of the frame's own quiet-Sun level, now
measured on C.  Note that level is NOT 1.0 -- the band median of C sits near
0.78, because the band is mostly not at disk centre -- so a detector must
measure it per frame exactly as it does on a raw frame, never assume it.

C is NaN wherever the frame is no-data (NaN or sub-floor, hard rule 10) or
wherever no observer sees the pixel.  It is never 0: "unobserved" and "seen
edge-on" are different statements, and conflating them is defect D15.
"""

from __future__ import annotations

import numpy as np

from .. import grid
from ..io import fits_map
from .efficiency import EfficiencyModel

__all__ = ["conditioned_frame", "effective_states", "frame_geometry"]


def conditioned_frame(frame: np.ndarray, mu: np.ndarray, quiet_sun: float,
                      model: EfficiencyModel, *,
                      lat: np.ndarray | None = None,
                      floor: float | None = None,
                      mu_floor: float | None = None,
                      ) -> tuple[np.ndarray, np.ndarray]:
    """``(contrast, eps_extrapolated)`` for one frame.

    ``mu_floor`` is the ROBUSTNESS variant only (preregistered.
    mu_floor_robustness).  The primary product passes ``None`` and conditions
    every pixel: a hard floor masks a region that is uniform in Carrington
    longitude when pooled over the window, but which within a single rotation
    is a three-lobed truncation locked to the sub-observer frame and therefore
    rotating at the Carrington rate -- hazard H1's own morphology, converted
    from a smooth multiplicative field into a hard aperture.
    """
    lat = grid.working_lat() if lat is None else np.asarray(lat, dtype=float)
    if quiet_sun is None or not np.isfinite(quiet_sun) or quiet_sun <= 0:
        raise ValueError(f"quiet_sun must be finite and positive, got {quiet_sun!r}")
    if frame.shape != mu.shape:
        raise ValueError(f"frame shape {frame.shape} != mu shape {mu.shape}")

    eps, extrap = model.evaluate(mu, lat[:, None])
    data = fits_map._mask_low(np.asarray(frame, dtype="float64"), floor)
    with np.errstate(invalid="ignore", divide="ignore"):
        c = data / (float(quiet_sun) * eps)
    if mu_floor is not None:
        c = np.where(np.isfinite(mu) & (mu >= float(mu_floor)), c, np.nan)
    c = np.where(np.isfinite(eps), c, np.nan)
    return c.astype("float32"), (extrap & np.isfinite(c))


def effective_states(states, frame, *, lat_limit: float = 60.0):
    """Drop the observer that contributed nothing to this frame.

    W2 built ``geom_0p4.zarr`` from the ephemeris alone, which is right for
    2443 of the 2446 science frames and WRONG for three.  On
    2013-03-11, 2011-10-27 and 2012-03-25 one observer contributed no pixels
    (defects D14 and D15), so the stored ``mu`` reports a good emission angle
    across a third of the map that nobody actually imaged -- and ``winner``
    names an observer that was not there.  Conditioning those frames against
    the stored geometry would divide real data by an epsilon chosen for the
    wrong viewing angle.

    The missing observer is identified from the pixels by
    :func:`..geometry.seams.fit_limb_cutoff`, which scores every (missing
    observer, limb cutoff) pair against the measured hole -- the same
    measurement that named it in W2, re-run rather than transcribed.  Returns
    ``(states, info)``; ``info['missing']`` is ``'none'`` on a healthy frame,
    where the states are returned unchanged.
    """
    from ..geometry import seams

    cand = seams.fit_limb_cutoff(frame, states, lat_limit=lat_limit)
    if not cand:
        return states, {"missing": "none", "jaccard": float("nan"),
                        "cutoff_deg": float("nan")}
    best = cand[0]
    if best["missing"] == "none":
        return states, best
    return ({k: v for k, v in states.items() if k != best["missing"]}, best)


def frame_geometry(states, frame=None, *, rule: str = "mu",
                   one_observer: bool = False):
    """``(mu, winner, info)`` for one frame, correcting a missing observer.

    ``one_observer=False`` is the fast path and simply evaluates the geometry
    for the given states.  Pass True only for a frame flagged
    ``partial_coverage`` or ``low_signal_wedge``, where :func:`effective_states`
    first works out which observer to drop; that costs a cutoff scan and is
    wasted on the 2443 healthy frames.
    """
    from ..geometry.emission import mu_and_winner

    info = {"missing": "none", "jaccard": float("nan"), "cutoff_deg": float("nan")}
    if one_observer:
        if frame is None:
            raise ValueError("one_observer=True needs the frame to identify the gap")
        states, info = effective_states(states, frame)
    mu, winner = mu_and_winner(states, rule=rule)
    return mu, winner, info
