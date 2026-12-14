"""The seams: where the compositor joined the instruments, predicted and measured.

Three jobs, in increasing ambition.

1. **Predict** where the winner-takes-all join falls, from the ephemeris.
2. **Measure** where it actually falls, from the pixels, and compare.  That
   tests the whole geometry chain end to end against the data rather than
   against another calculation.
3. **Test the grid's own Carrington convention**, which is the reason this
   module is more than a nicety.

ON (3), WHICH NOBODY HAS CHECKED.  The JHU/APL compositor placed every pixel
at a Carrington longitude using ITS OWN ephemeris.  If its convention differs
from sunpy's -- say it used the uniform-rate closed form, whose error is a
smooth annual oscillation of ~1.4 deg amplitude (defect D9) -- then every
longitude in the cube carries an ANNUAL-PERIOD WOBBLE.  That is a systematic
in exactly the coordinate Headline B measures, over a baseline of only 3.6
years.  The measured-minus-predicted seam residual, fitted against time, is
the test: a residual that wobbles annually at ~1.4 deg says the convention
differs and W3 must correct for it; a flat residual retires the risk.  Either
answer is a result.

THE MISSING-OBSERVER WEDGE TEST is the strongest check available and it costs
three frames.  On the three science frames where one observer contributes
nothing (defects D14 and D15), the region NO REMAINING OBSERVER CAN SEE is
burned into the data as a hole.  Predicting that hole names the missing
observer and measures the compositor's effective limb cutoff -- a number
nobody has and which W3 needs for the efficiency field.

Every longitude operation here wraps (defect D12).  No-data means NaN **or**
sub-floor, via :func:`stereo_butterflai.io.fits_map._mask_low` (hard rule 10):
unifying the two encodings is what makes D14 and D15 one comparable
measurement instead of two incomparable ones.
"""

from __future__ import annotations

from typing import Any, Mapping, Sequence

import numpy as np

from .. import grid
from ..io import fits_map
from .emission import NOBODY, OBSERVER_CODE, cos_heliocentric, mu_from_rho, winner_map

__all__ = ["no_data_columns", "longest_run", "run_to_lon", "predicted_unobserved",
           "fit_limb_cutoff", "seam_longitudes", "seam_curve", "seam_profile",
           "measure_seam", "stacked_seam_profile", "measure_seam_stacked",
           "seam_contrast"]


# --------------------------------------------------------- measuring a frame

def no_data_columns(frame: np.ndarray, lat_limit: float = 60.0,
                    column_frac: float = 0.5,
                    floor: float | None = None) -> np.ndarray:
    """Per-longitude mask: does this column carry essentially no data?

    "No data" is NaN **or** sub-floor, in one place, so the honest encoding
    (D14) and the dishonest one (D15) produce the same measurement and the
    three one-observer frames can be compared with each other.
    """
    band = fits_map._mask_low(frame, floor)[..., fits_map._band(frame, lat_limit), :]
    with np.errstate(invalid="ignore"):
        dead = np.isnan(band)
    return dead.mean(axis=-2) > column_frac


def longest_run(mask: np.ndarray) -> tuple[int, int]:
    """Longest contiguous True run in a circular mask, as ``(start, length)``.

    Circular: the run may cross the 0/360 seam, which is not an array edge
    (defect D12).  Returns ``(-1, 0)`` if nothing is True.
    """
    m = np.asarray(mask, dtype=bool)
    n = m.size
    if not m.any():
        return -1, 0
    if m.all():
        return 0, n
    doubled = np.concatenate([m, m])
    best_len = best_start = 0
    cur = 0
    for i, v in enumerate(doubled):
        if v:
            cur += 1
            if cur > best_len:
                best_len, best_start = cur, i - cur + 1
        else:
            cur = 0
    return int(best_start % n), int(min(best_len, n))


def run_to_lon(start: int, length: int, nlon: int | None = None) -> tuple[float, float, float]:
    """A column run as ``(lon_start, lon_end, width_deg)`` on the working grid."""
    nlon = nlon or grid.WORKING_NLON
    lon = grid.working_lon()
    if length <= 0:
        return (float("nan"), float("nan"), 0.0)
    return (float(lon[start % nlon]),
            float(lon[(start + length - 1) % nlon]),
            float(length * grid.WORKING_D))


# ------------------------------------------------- predicting a missing wedge

def predicted_unobserved(states: Mapping[str, Sequence[float]], *,
                         missing: str | None = None,
                         cutoff_deg: float = 90.0,
                         lat_limit: float = 60.0,
                         column_frac: float = 0.5) -> np.ndarray:
    """Columns no REMAINING observer sees, if ``missing`` contributed nothing.

    ``cutoff_deg`` is the compositor's effective per-observer limb cutoff: a
    pixel counts as seen only within that heliocentric angle of the observer's
    sub-point.  The geometric horizon is ~89.7 deg at 1 AU, but a compositor
    will not use data that close to the limb, and how close it does go is
    exactly what :func:`fit_limb_cutoff` measures instead of assuming.
    """
    lat = grid.working_lat()
    band = np.abs(lat) <= lat_limit
    seen = np.zeros((lat.size, grid.WORKING_NLON), dtype=bool)
    rho_cut = np.cos(np.radians(float(cutoff_deg)))
    for name, (lon_o, lat_o, r) in states.items():
        if name == missing or name not in OBSERVER_CODE:
            continue
        if not np.isfinite([lon_o, lat_o, r]).all():
            continue
        rho = cos_heliocentric(lon_o, lat_o)
        seen |= (rho >= rho_cut) & (mu_from_rho(rho, r) > 0)
    return (~seen)[band, :].mean(axis=0) > column_frac


def fit_limb_cutoff(frame: np.ndarray, states: Mapping[str, Sequence[float]], *,
                    cutoffs: np.ndarray | None = None,
                    lat_limit: float = 60.0,
                    column_frac: float = 0.5) -> list[dict[str, Any]]:
    """Which observer is missing, and at what limb cutoff, for one frame.

    Scores every (missing observer, cutoff) pair by the Jaccard overlap
    between the predicted unobserved columns and the measured ones, and
    returns the candidates sorted best first.  A measurement, not an
    assertion: if the three one-observer frames disagree about the cutoff,
    that is a finding about the compositor and belongs in the report.

    The per-observer geometry is computed ONCE and then thresholded, rather
    than rebuilt for each candidate -- the naive loop is ~70x more trig than
    the problem needs and turns a second into a timeout.
    """
    # 40 deg is well below any plausible compositor cutoff and 89.5 is the
    # geometric horizon; a scan that clips at its own floor reports the
    # floor rather than the measurement, which is how a 'consistent'
    # cutoff gets manufactured.
    cutoffs = (np.arange(40.0, 89.6, 0.5) if cutoffs is None
               else np.asarray(cutoffs, dtype=float))
    measured = no_data_columns(frame, lat_limit=lat_limit, column_frac=column_frac)
    s_m, l_m = longest_run(measured)
    meas_lon = run_to_lon(s_m, l_m)

    lat = grid.working_lat()
    band = np.abs(lat) <= lat_limit
    # cos(heliocentric angle) and the visibility mask, once per observer.
    rho = {}
    for name, (lon_o, lat_o, r) in states.items():
        if name not in OBSERVER_CODE or not np.isfinite([lon_o, lat_o, r]).all():
            continue
        rr = cos_heliocentric(lon_o, lat_o)[band, :]
        rho[name] = np.where(mu_from_rho(rr, r) > 0, rr, -2.0)

    out = []
    for missing in list(states) + [None]:
        if missing is not None and missing not in OBSERVER_CODE:
            continue
        present = [v for k, v in rho.items() if k != missing]
        if not present:
            continue
        best_rho = np.max(np.stack(present), axis=0)
        for c in cutoffs:
            pred = (best_rho < np.cos(np.radians(float(c)))).mean(axis=0) > column_frac
            inter = int((pred & measured).sum())
            union = int((pred | measured).sum())
            j = float(inter / union) if union else (0.0 if measured.any() else 1.0)
            s_p, l_p = longest_run(pred)
            out.append({
                "missing": missing or "none",
                "cutoff_deg": float(c),
                "jaccard": j,
                "measured_width_deg": meas_lon[2],
                "predicted_width_deg": run_to_lon(s_p, l_p)[2],
                "measured_lon": meas_lon[:2],
                "predicted_lon": run_to_lon(s_p, l_p)[:2],
            })
    return sorted(out, key=lambda r: -r["jaccard"])


# ------------------------------------------------------------- the seams

def seam_longitudes(states: Mapping[str, Sequence[float]], *, rule: str = "mu",
                    lat: float = 0.0) -> np.ndarray:
    """Predicted seam longitudes at one latitude, deg, ascending.

    A seam is a column where the winning observer changes.  Evaluated on one
    latitude row because the seam is a curve in (lat, lon) and the comparison
    against the data is made in the equatorial band where the signal is.
    """
    row = np.array([float(lat)])
    w = winner_map(states, rule=rule, lat=row)[0]
    lon = grid.working_lon()
    nxt = np.roll(w, -1)
    idx = np.flatnonzero((w != nxt) & (w != NOBODY) & (nxt != NOBODY))
    # Seam sits between column i and i+1; report the midpoint, wrapped.
    return np.sort(grid.wrap_lon(lon[idx] + grid.WORKING_D / 2.0))


def seam_curve(states: Mapping[str, Sequence[float]], *, rule: str = "mu",
               lat_limit: float = 45.0) -> np.ndarray:
    """The seam longitude at EVERY latitude row in the band, not just one.

    The boundary between two observers is where their claims are equal, and
    with different sub-observer latitudes that is a tilted CURVE, not a
    meridian.  Measuring a tilted seam by taking a median down each column
    smears it across the window and destroys exactly the signal being looked
    for.  Returns an array of shape ``(n_band_rows, n_seams)``, NaN where a
    row has no such seam.
    """
    lat = grid.working_lat()
    band = np.abs(lat) <= lat_limit
    rows = np.flatnonzero(band)
    lon = grid.working_lon()
    w = winner_map(states, rule=rule)[band, :]
    out = []
    for r in range(w.shape[0]):
        row = w[r]
        nxt = np.roll(row, -1)
        idx = np.flatnonzero((row != nxt) & (row != NOBODY) & (nxt != NOBODY))
        out.append(np.sort(grid.wrap_lon(lon[idx] + grid.WORKING_D / 2.0)))
    n = max((len(o) for o in out), default=0)
    arr = np.full((len(out), n), np.nan)
    for r, o in enumerate(out):
        arr[r, :len(o)] = o
    return arr


def stacked_seam_profile(frame: np.ndarray, seam_lons: np.ndarray,
                         half_width_deg: float = 12.0,
                         lat_limit: float = 45.0,
                         floor: float | None = None) -> np.ndarray:
    """Gradient profile vs OFFSET FROM THE PREDICTED SEAM, stacked over latitude.

    Each latitude row is shifted so its own predicted seam sits at offset
    zero, and the rows are then median-stacked.  That removes the seam's tilt
    exactly -- rather than hoping it is small -- and buys signal-to-noise from
    the ~220 rows in the band.  The median, not the mean, so one bright active
    region sitting on the seam cannot create a peak by itself.

    ``seam_lons`` is one column of :func:`seam_curve`: the seam longitude for
    each row.  Returns the stacked profile, normalised by the frame's own
    quiet-Sun median (hard rule 2: never an absolute DN/s level).
    """
    masked = fits_map._mask_low(frame, floor)
    band = masked[fits_map._band(frame, lat_limit), :]
    qs = fits_map.quiet_sun_level(masked)
    d = np.abs(band - np.roll(band, 1, axis=-1))
    lon = grid.working_lon()
    half = int(round(half_width_deg / grid.WORKING_D))
    win = np.full((band.shape[0], 2 * half + 1), np.nan)
    for r in range(band.shape[0]):
        if not np.isfinite(seam_lons[r]):
            continue
        centre = int(np.argmin(np.abs(grid.lon_delta(lon, seam_lons[r]))))
        idx = (np.arange(centre - half, centre + half + 1)) % lon.size
        win[r] = d[r, idx]
    with np.errstate(invalid="ignore"):
        prof = np.nanmedian(win, axis=0)
    return prof / qs if np.isfinite(qs) and qs > 0 else prof


def measure_seam_stacked(prof: np.ndarray, half_width_deg: float = 12.0
                         ) -> dict[str, float]:
    """Peak of a stacked profile: its offset from the prediction, and contrast.

    The offset IS the residual -- the profile is already centred on the
    prediction -- so no second subtraction is needed and there is no way to
    get its sign backwards.
    """
    if not np.isfinite(prof).any():
        return {"residual_deg": float("nan"), "contrast": float("nan")}
    offsets = (np.arange(prof.size) - prof.size // 2) * grid.WORKING_D
    k = int(np.nanargmax(prof))
    base = float(np.nanmedian(prof))
    # A zero baseline means the window has no background gradient at all,
    # which no real frame has; contrast against it is not a number and is
    # reported as NaN rather than as a spuriously large ratio.
    contrast = float(prof[k] / base) if base > 0 else float("nan")
    return {"residual_deg": float(offsets[k]), "contrast": contrast}


def seam_profile(frame: np.ndarray, lat_limit: float = 45.0,
                 floor: float | None = None) -> np.ndarray:
    """Per-longitude relative gradient ``|dI/dlon|``, robust to active regions.

    Median over latitude rows, not mean: a single bright active region sitting
    on a column would otherwise dominate the column's gradient and masquerade
    as a seam.  Normalised by the frame's own quiet-Sun median, never an
    absolute DN/s level (hard rule 2 / defect D4).  Wrap-aware by construction
    -- the difference is taken against ``np.roll``, so the 0/360 column is an
    ordinary neighbour and not an edge (defect D12).
    """
    masked = fits_map._mask_low(frame, floor)
    band = masked[..., fits_map._band(frame, lat_limit), :]
    qs = fits_map.quiet_sun_level(masked)
    d = np.abs(band - np.roll(band, 1, axis=-1))
    with np.errstate(invalid="ignore"):
        prof = np.nanmedian(d, axis=-2)
    return prof / qs if np.isfinite(qs) and qs > 0 else prof


def measure_seam(profile: np.ndarray, predicted_lon: float,
                 half_width_deg: float = 12.0) -> dict[str, float]:
    """Locate the gradient peak nearest a predicted seam.

    Returns the measured longitude, the signed residual against the
    prediction, and the peak's height relative to the profile's own median --
    a contrast of 1.0 means "no seam here", so the residual can be weighted or
    discarded on a frame where the seam is simply not visible.
    """
    lon = grid.working_lon()
    half = int(round(half_width_deg / grid.WORKING_D))
    centre = int(np.argmin(np.abs(grid.lon_delta(lon, predicted_lon))))
    idx = (np.arange(centre - half, centre + half + 1)) % lon.size
    window = profile[idx]
    if not np.isfinite(window).any():
        return {"measured_lon": float("nan"), "residual_deg": float("nan"),
                "contrast": float("nan")}
    k = int(np.nanargmax(window))
    base = float(np.nanmedian(profile))
    measured = float(lon[idx[k]])
    return {
        "measured_lon": measured,
        "residual_deg": float(grid.lon_delta(measured, predicted_lon)),
        "contrast": float(window[k] / base) if base > 0 else float("nan"),
    }


def seam_contrast(profile: np.ndarray, seam_lons: Sequence[float],
                  half_width_deg: float = 12.0,
                  rng: np.random.Generator | None = None,
                  n_control: int = 64) -> dict[str, float]:
    """Is there more gradient at the seams than at arbitrary longitudes?

    The control is the identical statistic at ``n_control`` random longitudes
    drawn away from every seam.  Without it "we found a gradient" and "the Sun
    has gradients" are the same sentence.  Returns the seam mean, the control
    mean and their ratio.
    """
    rng = rng or np.random.default_rng(0)
    lon = grid.working_lon()
    half = int(round(half_width_deg / grid.WORKING_D))

    def window_mean(centre_lon: float) -> float:
        c = int(np.argmin(np.abs(grid.lon_delta(lon, centre_lon))))
        idx = np.arange(c - half, c + half + 1) % lon.size
        return float(np.nanmean(profile[idx]))

    seam = [window_mean(s) for s in seam_lons]
    far = []
    tries = 0
    while len(far) < n_control and tries < n_control * 20:
        tries += 1
        cand = float(rng.uniform(0, 360))
        if min(abs(grid.lon_delta(cand, s)) for s in seam_lons) < 3 * half_width_deg:
            continue
        far.append(window_mean(cand))
    sm = float(np.nanmean(seam)) if seam else float("nan")
    cm = float(np.nanmean(far)) if far else float("nan")
    return {"seam_mean": sm, "control_mean": cm,
            "ratio": sm / cm if cm and np.isfinite(cm) and cm > 0 else float("nan"),
            "n_seams": len(seam), "n_control": len(far)}
