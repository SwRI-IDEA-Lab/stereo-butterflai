"""Per-position apertures and the time-series statistics Arm B is built from.

THE QUESTION THIS SERVES.  If a new region emerges inside an existing EUV
envelope, the two sunspot groups inside that envelope should have
**independent** brightness histories: one rises while the other does not.  If
the envelope is genuinely one region, the two apertures should move together.
Everything here exists to make that comparison without the three ways it can
be faked.

**The observable is a RISE, not a spike.**  OUTLINE records that EUV
brightening lags photospheric emergence by <= 12 h here, so an emergence is
2-4 frames of growth at the FITS' 12-hour cadence and 4-8 at the PNGs' 6.  A
single-frame excursion at this sampling is far more likely a flare or an
eruption than an emergence, which is why :func:`transient_fraction` exists:
the expectation that transients do not dominate is **measured and recorded**,
not assumed.

THREE WAYS THE COMPARISON CAN BE FAKED, AND THE GUARD FOR EACH.

1. **The emission angle.**  A region rotating toward disc centre brightens for
   geometric reasons alone.  The conditioned field removes the mean
   centre-to-limb curve, but defect D20 says that curve is
   brightness-dependent and W3b's correction is weakest exactly over
   active-region cores -- so a residual mu trend survives where it does the
   most damage.  :func:`regress_out` removes it per aperture, and the probe
   reports every statistic's remaining mu correlation as its H1 check.
2. **The common mode.**  Two apertures in one envelope share the envelope.
   Any whole-object brightening -- real or instrumental -- correlates them
   for free.  :func:`remove_common_mode` subtracts the across-aperture level
   at each epoch, so what is compared is each aperture's DEPARTURE from its
   own envelope.
3. **The scale.**  The PNG channels are byte-scaled with an unknown
   per-frame mapping (``io/png_map.py``), so a Pearson correlation of two PNG
   series is not comparable to one of two FITS series.  :func:`decorrelation`
   is therefore **Spearman**: monotone-invariant, so the same number means
   the same thing on the conditioned contrast and on an 8-bit index, which is
   what lets Arm B's 12-hour and 6-hour answers sit in one table.

Nothing here thresholds, splits, selects or fits a rotation law.
"""

from __future__ import annotations

import numpy as np

from .. import grid

__all__ = ["aperture_mask", "aperture_stat", "regress_out",
           "remove_common_mode", "decorrelation", "growth_metrics",
           "transient_fraction"]


def aperture_mask(lon_c: float, lat_c: float, radius_deg: float = 1.0
                  ) -> np.ndarray:
    """A circular aperture on the working grid, wrap-aware.

    Great-circle-ish rather than a lon/lat box: a box of fixed degree width is
    physically wider at the equator than at |lat| 50, so a box would make the
    aperture a function of latitude and quietly turn the statistic into one
    too.  Longitude separation goes through ``grid.lon_delta``, because a raw
    subtraction puts a seam-straddling aperture 360 deg away (defect D12).
    """
    lat = grid.working_lat()
    lon = grid.working_lon()
    dlon = grid.lon_delta(lon[None, :], float(lon_c))
    dlat = lat[:, None] - float(lat_c)
    # cos(lat) on the longitude leg: a degree of longitude is shorter at high
    # latitude, and the aperture must be a disc on the Sun, not on the array.
    x = dlon * np.cos(np.deg2rad(lat[:, None]))
    return (x * x + dlat * dlat) <= float(radius_deg) ** 2


def aperture_stat(field: np.ndarray, lon_c: float, lat_c: float, *,
                  radius_deg: float = 1.0, stat: str = "median",
                  min_cover: float = 0.0) -> float:
    """One aperture's level on one frame.

    Median by default.  A mean over a small aperture that clips an object
    edge is dragged by whichever side of the edge it caught, and defect D28 is
    this project's record of what a non-robust estimator does to a statistic
    built from few samples.

    ``min_cover`` is the fraction of the aperture's own cells that must carry
    data before a value is returned at all.  It defaults to 0 -- ANY finite
    cell answers -- which is what the 12-hour FITS arm was measured with and
    is kept so that number does not move.  The PNG arm passes 0.5, because
    377 PNG frames carry a no-coverage wedge above 10% and an aperture half
    inside one would otherwise report the median of whichever half was
    observed: a level set by the gap's edge, dressed as a measurement.  That
    is D15's shape -- a missing observer that every guard passes.
    """
    ap = aperture_mask(lon_c, lat_c, radius_deg)
    m = ap & np.isfinite(field)
    n_ap = int(ap.sum())
    if not m.any() or (min_cover > 0.0 and n_ap
                       and m.sum() < min_cover * n_ap):
        return float("nan")
    v = field[m]
    if stat == "median":
        return float(np.median(v))
    if stat == "mean":
        return float(np.mean(v))
    if stat == "p90":
        return float(np.percentile(v, 90))
    if stat == "max":
        return float(np.max(v))
    raise ValueError(f"unknown stat {stat!r}")


def regress_out(y: np.ndarray, x: np.ndarray, *, deg: int = 1) -> np.ndarray:
    """``y`` with its polynomial dependence on ``x`` removed.

    Used for the mu trend.  Linear by default and deliberately low order: the
    point is to remove a monotone geometric ramp, and a high-order fit over a
    handful of epochs would start absorbing the very growth being looked for.
    Returns NaN where either input is NaN, so a partly-covered series does not
    silently become a shorter one.
    """
    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    out = np.full(y.shape, np.nan)
    ok = np.isfinite(y) & np.isfinite(x)
    if ok.sum() <= deg + 1 or np.ptp(x[ok]) == 0:
        out[ok] = y[ok] - np.nanmean(y[ok])
        return out
    c = np.polyfit(x[ok], y[ok], deg)
    out[ok] = y[ok] - np.polyval(c, x[ok])
    return out


def remove_common_mode(series: np.ndarray) -> np.ndarray:
    """Subtract the across-aperture median at each epoch.

    ``series`` is ``(n_apertures, n_epochs)``.  With two apertures the common
    mode is their mean and the residuals are equal and opposite -- which is
    fine and is the point: what survives is the ANTI-correlated part, the
    thing that says one rose while the other did not.  The probe reports the
    common mode itself beside the residuals so a reader can see how much was
    removed.
    """
    s = np.asarray(series, dtype=float)
    cm = np.nanmedian(s, axis=0)
    return s - cm[None, :]


def decorrelation(a: np.ndarray, b: np.ndarray) -> dict[str, float]:
    """Spearman correlation of two aperture series, and the n behind it.

    Spearman, not Pearson: monotone-invariant, so a byte-scaled PNG series and
    a conditioned-contrast series give comparable numbers (``io/png_map.py``).
    The count travels with the coefficient because a correlation from four
    epochs and one from forty are not the same measurement -- the rule W6's
    ``recall_by`` follows for the same reason.
    """
    from scipy.stats import spearmanr

    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    ok = np.isfinite(a) & np.isfinite(b)
    n = int(ok.sum())
    if n < 4:
        return {"rho": float("nan"), "p": float("nan"), "n": n}
    r = spearmanr(a[ok], b[ok])
    return {"rho": float(r.statistic), "p": float(r.pvalue), "n": n}


def growth_metrics(t_days: np.ndarray, y: np.ndarray) -> dict[str, float]:
    """When this aperture rose, in the shape the project already uses.

    ``t_half`` is the first crossing of **50% of this aperture's own peak**,
    measured from its own minimum -- the fraction-of-own-peak form that
    OUTLINE section 7 pre-registered as the primary emergence definition.
    Reusing that shape is deliberate: a diagnostic that invented a different
    growth measure could not be compared with the emergence times W10 will
    publish.

    No curve is fitted.  ``rise_rate`` is the straight slope from the minimum
    to the peak, which is a description, not a model.
    """
    t = np.asarray(t_days, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(t) & np.isfinite(y)
    out = {"n_epochs": int(ok.sum()), "t_peak": np.nan, "t_half": np.nan,
           "peak_value": np.nan, "rise_rate": np.nan, "t_min": np.nan}
    if ok.sum() < 3:
        return out
    t, y = t[ok], y[ok]
    o = np.argsort(t)
    t, y = t[o], y[o]
    ip = int(np.argmax(y))
    out["t_peak"] = float(t[ip])
    out["peak_value"] = float(y[ip])
    if ip == 0:
        return out                       # the peak is at the left edge: no rise
    im = int(np.argmin(y[:ip + 1]))
    out["t_min"] = float(t[im])
    lo, hi = float(y[im]), float(y[ip])
    if hi <= lo:
        return out
    half = lo + 0.5 * (hi - lo)
    seg = np.flatnonzero(y[im:ip + 1] >= half)
    if seg.size:
        out["t_half"] = float(t[im + seg[0]])
    dt = float(t[ip] - t[im])
    out["rise_rate"] = (hi - lo) / dt if dt > 0 else np.nan
    return out


def transient_fraction(y: np.ndarray, n_sigma: float = 3.0) -> float:
    """Fraction of epochs that are SINGLE-FRAME excursions.

    An epoch counts when it exceeds the series median by ``n_sigma`` robust
    deviations **and neither neighbour does**.  That is a flare or an
    eruption, not a rise, and the PI's expectation is that these do not
    dominate.  This is what records whether that held, which is the house
    rule: measure the assumption rather than inherit it.
    """
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(y)
    if ok.sum() < 5:
        return float("nan")
    v = y[ok]
    med = float(np.median(v))
    mad = float(np.median(np.abs(v - med)))
    if mad > 0:
        hot = (v - med) > n_sigma * 1.4826 * mad
    else:
        # DEGENERATE, AND IT MATTERS.  A series that is flat except for one
        # excursion has MAD exactly 0, so a scale-based test divides by
        # nothing and the obvious answer is to return 0.0 -- "no transients"
        # for a series that is one transient.  That is wrong in the
        # reassuring direction, which is defect D30's whole shape.  With no
        # spread to measure against, ANY departure above the median is the
        # excursion.
        hot = v > med
    lone = hot.copy()
    lone[1:-1] &= ~hot[:-2] & ~hot[2:]
    if hot.size:
        lone[0] = hot[0] and not hot[1]
        lone[-1] = hot[-1] and not hot[-2]
    return float(lone.mean())
