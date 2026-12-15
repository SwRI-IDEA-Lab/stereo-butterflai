"""Separate a Carrington-fixed term from an observer-locked one: hazard H1.

THE HAZARD.  Scoping decomposed a 200-frame block of PNG brightness into
``f(phi)`` fixed in Carrington longitude plus ``g(phi - L0(t))`` locked to the
observers, and found ``g`` dominated by azimuthal mode **m = 3** (|FFT| = 4.4,
9.1, **24.4**, 1.2, 0.8, 6.1 for m = 1..6), with its three minima on the
sub-observer longitudes and its maxima on the seams between them -- EUV limb
brightening at large emission angle.  Its amplitude was ~44% of the real
Carrington-fixed structure.  Because sub-observer longitudes circulate once per
27.2753 d, that pattern rotates in the Carrington frame at EXACTLY the
Carrington rate, which is the period an active-longitude search targets.

WHY W3 CAN IDENTIFY IT AND SCOPING COULD NOT.  Over a 50-day block ``f`` and
``g`` are partly degenerate, and the scoping note says so.  Over the science
window the observer configuration moves ~80 deg -- the A-B gap through the far
side runs 182 deg in 2011Q1 to 326 deg in 2014Q3 -- so the observer-locked
pattern slides bodily through the Carrington frame.  The degeneracy lifts, and
the separation is identified by the data rather than assumed.

The decomposition is additive and therefore has one exact degeneracy: adding a
constant to ``f`` and subtracting it from ``g`` changes nothing.  It is removed
by forcing ``g`` to zero mean, not left to the iteration to settle arbitrarily.
"""

from __future__ import annotations

import numpy as np

from .. import grid
from ..io import fits_map

__all__ = ["longitude_profile", "decompose", "mode_spectrum", "mode_amplitude"]


def longitude_profile(frame: np.ndarray, lat_limit: float = 50.0,
                      floor: float | None = None,
                      lat: np.ndarray | None = None,
                      apply_floor: bool = True) -> np.ndarray:
    """Median brightness per longitude over ``|lat| <= lat_limit``, self-normalised.

    ``apply_floor`` MUST be False for a conditioned contrast.  The D15 no-data
    floor is **10 DN/s**, an absolute intensity; a contrast field sits near 1,
    so applying the floor to it marks all but the brightest active-region
    pixels as "no data".  Measured when this was got wrong: the conditioned
    profile came back with 33 to 158 finite longitudes out of 900, and the
    resulting decomposition reported a Carrington-fixed rms seven times the raw
    one.  The contrast has already been floored on the raw data it was built
    from (``condition.conditioned_frame``), so flooring it again is both wrong
    and redundant.

    Self-normalisation by the profile's own median is what the scoping
    statistic did, and it is kept so the W3 number is comparable to the
    scoping number rather than merely similar to it.  It also makes the
    statistic blind to hazard H2's secular drift without any reference to
    epsilon, so the before-conditioning spectrum is not quietly pre-corrected.
    """
    lat = grid.working_lat() if lat is None else np.asarray(lat, dtype=float)
    band = np.abs(lat) <= float(lat_limit)
    data = np.asarray(frame, dtype="float64")
    if apply_floor:
        data = fits_map._mask_low(data, floor)
    with np.errstate(invalid="ignore"):
        prof = np.nanmedian(data[band, :], axis=0)
    med = np.nanmedian(prof)
    if not np.isfinite(med) or med == 0:
        return np.full(prof.shape, np.nan)
    return prof / med


def decompose(profiles: np.ndarray, shift_deg: np.ndarray, *,
              iterations: int = 200, tol: float = 1e-10
              ) -> dict[str, np.ndarray]:
    """Alternating least squares for ``P[t, j] ~ f[j] + g[j - shift(t)]``.

    ``profiles`` is ``(nframes, nlon)`` and ``shift_deg`` is the observer-frame
    origin per frame -- the sub-Earth Carrington longitude ``L0``, so ``g`` is
    a function of ``phi - L0`` exactly as in the scoping measurement.

    Longitude is circular, so the shift is a ``np.roll`` and never a slice
    (defect D12: the seam at 0/360 is not an array edge).  NaNs are carried
    through as missing rather than zero-filled, which matters because the three
    one-observer frames and the ramp-in era have genuinely unobserved
    longitudes.
    """
    P = np.asarray(profiles, dtype="float64")
    if P.ndim != 2:
        raise ValueError("profiles must be (nframes, nlon)")
    nt, nlon = P.shape
    step = 360.0 / nlon
    s = np.round(np.asarray(shift_deg, dtype="float64") / step).astype(int) % nlon
    if s.size != nt:
        raise ValueError("shift_deg must have one entry per frame")

    obs = np.isfinite(P)
    if not obs.any():
        raise ValueError("profiles are entirely NaN")

    f = np.where(obs.any(axis=0), np.nanmean(np.where(obs, P, np.nan), axis=0), 0.0)
    g = np.zeros(nlon)

    def _roll_back(arr2d: np.ndarray) -> np.ndarray:
        """Each row rolled into the observer frame."""
        return np.array([np.roll(r, -k) for r, k in zip(arr2d, s)])

    prev = np.inf
    for _ in range(int(iterations)):
        # g given f, in the observer frame
        R = _roll_back(np.where(obs, P - f[None, :], np.nan))
        with np.errstate(invalid="ignore"):
            g = np.nanmean(R, axis=0)
        g = np.where(np.isfinite(g), g, 0.0)
        g -= np.mean(g)                      # fix the additive degeneracy

        # f given g, in the Carrington frame
        G = np.array([np.roll(g, k) for k in s])
        with np.errstate(invalid="ignore"):
            f = np.nanmean(np.where(obs, P - G, np.nan), axis=0)
        f = np.where(np.isfinite(f), f, 0.0)

        model = f[None, :] + np.array([np.roll(g, k) for k in s])
        rss = float(np.nansum(np.where(obs, (P - model) ** 2, 0.0)))
        if abs(prev - rss) <= tol * max(rss, 1e-30):
            break
        prev = rss

    model = f[None, :] + np.array([np.roll(g, k) for k in s])
    resid = np.where(obs, P - model, np.nan)
    rms = lambda a: float(np.sqrt(np.nanmean(np.asarray(a, dtype=float) ** 2)))
    p5p95 = lambda a: float(np.nanpercentile(a, 95) - np.nanpercentile(a, 5))
    return {
        "f": f, "g": g, "residual": resid,
        "rms_total": rms(np.where(obs, P - np.nanmean(P), np.nan)),
        "rms_f": rms(f - np.mean(f)), "rms_g": rms(g),
        "rms_residual": rms(resid),
        "amp_f": p5p95(f), "amp_g": p5p95(g),
        "ratio_g_over_f": float(p5p95(g) / p5p95(f)) if p5p95(f) else np.nan,
    }


def mode_spectrum(g: np.ndarray, max_mode: int = 8) -> np.ndarray:
    """``|FFT|`` of the observer-locked term for ``m = 1..max_mode``.

    Returned on the same convention as the scoping measurement -- the raw
    modulus of the discrete transform of the profile -- so the numbers are
    directly comparable to its 4.4, 9.1, 24.4, 1.2, 0.8, 6.1.
    """
    g = np.asarray(g, dtype="float64")
    g = np.where(np.isfinite(g), g, 0.0)
    return np.abs(np.fft.rfft(g - g.mean()))[1:max_mode + 1]


def mode_amplitude(g: np.ndarray, m: int) -> float:
    """Peak-to-trough amplitude carried by a single azimuthal mode."""
    g = np.asarray(g, dtype="float64")
    g = np.where(np.isfinite(g), g, 0.0)
    return float(2.0 * 2.0 * np.abs(np.fft.rfft(g - g.mean()))[m] / g.size)
