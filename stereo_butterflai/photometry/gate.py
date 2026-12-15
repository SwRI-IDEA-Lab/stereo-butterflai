"""The W3 gate statistic: can the observer-locked systematic fake a longitude?

THE PRE-REGISTERED CRITERION (preregistered.gate_max_sigma, committed before
the gate was first run, so the config hash is evidence it was not chosen after
seeing the answer):

    Take detected object counts as a function of longitude IN THE OBSERVER
    FRAME -- that is, binned on ``phi - L0`` -- stacked over the ~48 Carrington
    rotations of the science window.  The gate PASSES if the modulation that
    component carries is below ``gate_max_sigma`` Poisson sigma of that same
    stack: the systematic cannot, on its own, manufacture a detection at the
    significance W9 will later test at.

WHY THE OBSERVER FRAME IS THE RIGHT FRAME.  Sub-observer longitudes circulate
once per 27.2753 d, so anything locked to them rotates in the Carrington frame
at exactly the Carrington rate -- the period an active-longitude search
targets.  A modulation that is flat in ``phi`` but structured in ``phi - L0``
is precisely the systematic; one structured in ``phi`` is the Sun.

A CAVEAT THIS MODULE REPORTS RATHER THAN HIDES.  The Poisson floor treats every
DETECTION as independent, and they are not: at a 12-hour cadence one object is
re-detected on ~10 consecutive frames.  The true number of independent events
is the number of TRACKS, which does not exist until W5.  The Poisson floor is
therefore too tight -- it makes the gate harder to pass, not easier, so the
pre-registered criterion errs toward killing Headline B rather than toward
waving it through.  :func:`gate_statistic` also returns an empirical
alternative, the rotation-to-rotation scatter of the same profile, which
absorbs the within-rotation correlation without needing a tracker.  Both are
reported; the pre-registered one decides.
"""

from __future__ import annotations

import numpy as np

from .. import grid

__all__ = ["observer_frame_longitude", "profile_by_rotation", "gate_statistic"]


def observer_frame_longitude(lon: np.ndarray, l0: np.ndarray) -> np.ndarray:
    """``phi - L0`` wrapped to [0, 360).  Uses grid.lon_delta, never raw subtraction."""
    return grid.lon_delta(np.asarray(lon, dtype=float),
                          np.asarray(l0, dtype=float)) % 360.0


def profile_by_rotation(rel_lon: np.ndarray, rotation: np.ndarray,
                        n_bins: int) -> tuple[np.ndarray, np.ndarray]:
    """``(counts[nrot, n_bins], rotations)`` -- object counts per observer-frame bin."""
    rel_lon = np.asarray(rel_lon, dtype=float)
    rotation = np.asarray(rotation)
    rots = np.unique(rotation)
    edges = np.linspace(0.0, 360.0, int(n_bins) + 1)
    out = np.zeros((rots.size, int(n_bins)), dtype=float)
    for i, r in enumerate(rots):
        m = rotation == r
        out[i], _ = np.histogram(rel_lon[m], bins=edges)
    return out, rots


def gate_statistic(counts: np.ndarray, *, mode: int = 3) -> dict[str, float]:
    """Score a per-rotation observer-frame count profile against the gate.

    ``counts`` is ``(nrot, n_bins)`` from :func:`profile_by_rotation`.

    Returns, among others:

    ``sigma_poisson``
        the PRE-REGISTERED statistic -- the stacked profile's modulation
        amplitude in units of the Poisson sd of a bin, ``sqrt(N / n_bins)``.
    ``sigma_empirical``
        the same amplitude against the rotation-to-rotation standard error of
        the mean profile, which absorbs the within-rotation correlation that
        the Poisson floor ignores.
    ``amp_m``, ``frac_m``
        the amplitude carried by azimuthal mode ``mode`` (3 for hazard H1) in
        counts and as a fraction of the mean bin count.
    """
    counts = np.asarray(counts, dtype=float)
    if counts.ndim != 2 or counts.size == 0:
        raise ValueError("counts must be (nrot, n_bins) and non-empty")
    nrot, nb = counts.shape
    stacked = counts.sum(axis=0)
    total = float(stacked.sum())
    if total <= 0:
        raise ValueError("no detections in the profile")
    mean_bin = total / nb

    dev = stacked - mean_bin
    spec = np.abs(np.fft.rfft(dev)) * 2.0 / nb          # Fourier amplitudes
    amp_m = float(spec[mode]) if mode < spec.size else float("nan")
    amp_total = float(np.sqrt(np.mean(dev ** 2)) * np.sqrt(2.0))  # rms -> amplitude

    sd_poisson = float(np.sqrt(mean_bin))
    # Rotation-to-rotation scatter of the per-bin count, scaled to the stack.
    sd_emp = float(np.mean(np.std(counts, axis=0, ddof=1)) * np.sqrt(nrot))

    return {
        "n_rotations": float(nrot), "n_bins": float(nb), "n_detections": total,
        "mean_bin": mean_bin,
        "amp_m": amp_m, "frac_m": amp_m / mean_bin,
        "amp_total": amp_total, "frac_total": amp_total / mean_bin,
        "sd_poisson": sd_poisson, "sd_empirical": sd_emp,
        "sigma_poisson": amp_m / sd_poisson if sd_poisson else float("nan"),
        "sigma_empirical": amp_m / sd_emp if sd_emp else float("nan"),
        "sigma_poisson_total": amp_total / sd_poisson if sd_poisson else float("nan"),
    }
