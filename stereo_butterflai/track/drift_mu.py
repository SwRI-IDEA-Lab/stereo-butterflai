"""W6: remove the emission-angle systematic from W5's measured drift profile.

**Why this is W6's and not W5's.**  W5 measured the systematic and said what
it costs: the residual from the pre-registered law runs **-0.91 deg/day at
mu 0.2-0.3 to +0.27 at mu 0.9-1.0**, a swing of ~1.2 deg/day locked to
emission angle, while ``allen`` and ``howard`` differ by only **0.114 deg/day
at the equator** and 0.008 by |lat| 30.  The instrument is therefore ten times
the signal any sunspot-versus-plage comparison would be looking for, and W5's
report hands W6 the job of removing it first.

**What this module does and does not do** (PI decision Q4, 2026-12-16).  It
removes the systematic and publishes the corrected profile, because W9's null
and W10's mechanism discriminator both need it.  It does **not** compare
sunspot drift to plage drift -- that is W10's, where the discriminator lives
-- and ``preregistered.crosslink.drift_mu.compares_spot_vs_plage`` is
validated false.  **It publishes no rotation rate** (hard rules 7 and 15), and
``allen`` is still not a sunspot law (defect D24).

**The mechanism, so the correction is not a black box.**  A detected
footprint is eroded at the limb, where the contrast against the conditioned
quiet Sun is weakest, so the surviving pixels sit preferentially on the
disk-centre side and the centroid creeps that way.  The observers circulate in
Carrington longitude at exactly the Carrington rate, so that creep is apparent
motion at the period Headline B targets.  The correction subtracts the
*measured* median residual in each mu bin -- an empirical, shape-free removal
of exactly the thing W5 measured.

**The median, never an inverse-variance mean (defect D28).**  A formal OLS
slope error on a three-point fit manufactures false precision: W5 found
neighbouring latitude bins at +1.249 and -1.937 deg/day carrying error bars of
+-0.010.  ``preregistered.crosslink.drift_mu.estimator`` is validated
``median`` for that reason.

**IT MAY NEVER BE IMPORTED BY ``track/rotation.py``.**  The corrected drift is
still an OUTPUT.  Hard rule 15 forbids a measured rate becoming a predictor,
and the rule is structural: ``rotation.py`` imports neither ``drift.py`` nor
this module, and ``verify_w6.py`` parses the source to prove it.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from . import rotation

__all__ = ["MU_CORRECTION_COLUMNS", "fit_mu_residual", "apply_mu_correction",
           "corrected_profile", "separation_context"]

MU_CORRECTION_COLUMNS = ("mu_lo", "mu_hi", "mu_mid", "n_tracks",
                         "residual_median", "residual_mad", "residual_err")


def fit_mu_residual(drifts: pd.DataFrame, *, bins, law: str | None = None,
                    mu_col: str = "mean_mu") -> pd.DataFrame:
    """The median drift residual from the pre-registered law, per mu bin.

    This IS the systematic, measured on the same tracks the profile is built
    from.  No functional form is imposed: the correction is a lookup, because
    nothing in the literature says what shape a centroid-erosion bias should
    have and inventing one would be fitting a story.
    """
    law = law or rotation.tracker_law()
    d = drifts.dropna(subset=["drift_deg_per_day", mu_col, "mean_lat"]).copy()
    pred = rotation.carrington_drift(d["mean_lat"].to_numpy(), law)
    d["residual"] = d["drift_deg_per_day"].to_numpy() - pred

    edges = np.asarray(list(bins), dtype=float)
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = (d[mu_col].to_numpy() >= lo) & (d[mu_col].to_numpy() < hi)
        g = d.loc[sel, "residual"]
        n = int(g.notna().sum())
        med = float(g.median()) if n else np.nan
        mad = float((g - med).abs().median()) if n else np.nan
        rows.append({
            "mu_lo": float(lo), "mu_hi": float(hi),
            "mu_mid": float(0.5 * (lo + hi)), "n_tracks": n,
            "residual_median": med, "residual_mad": mad,
            "residual_err": (1.4826 * mad / np.sqrt(n)
                             if n > 1 and np.isfinite(mad) else np.nan),
        })
    return pd.DataFrame(rows)[list(MU_CORRECTION_COLUMNS)]


def apply_mu_correction(drifts: pd.DataFrame, correction: pd.DataFrame, *,
                        mu_col: str = "mean_mu") -> pd.DataFrame:
    """Subtract each track's own mu bin's median residual from its drift.

    A track whose mu falls in a bin with no measurement keeps its raw drift
    and is flagged ``mu_corrected = False``.  Dropping it instead would make
    the corrected profile a different population from the raw one, and the
    two are published side by side precisely so they can be compared.
    """
    out = drifts.copy()
    lo = correction["mu_lo"].to_numpy()
    hi = correction["mu_hi"].to_numpy()
    med = correction["residual_median"].to_numpy()

    mu = out[mu_col].to_numpy(dtype=float)
    shift = np.full(mu.shape, np.nan)
    for a, b, m in zip(lo, hi, med):
        if not np.isfinite(m):
            continue
        shift[(mu >= a) & (mu < b)] = m
    out["mu_residual_applied"] = shift
    out["mu_corrected"] = np.isfinite(shift)
    out["drift_deg_per_day_corrected"] = np.where(
        np.isfinite(shift),
        out["drift_deg_per_day"].to_numpy(dtype=float) - shift,
        out["drift_deg_per_day"].to_numpy(dtype=float))
    return out


def corrected_profile(drifts: pd.DataFrame, bins: np.ndarray,
                      laws: tuple[str, ...] | None = None) -> pd.DataFrame:
    """Latitude profile of the CORRECTED drift, beside the raw one.

    Same bins and the same estimator as W5's ``drift.drift_profile``, so the
    two tables line up row for row and the correction's effect is read off the
    difference rather than off two differently binned curves.
    """
    laws = tuple(laws or rotation.available_laws())
    d = drifts.dropna(subset=["drift_deg_per_day_corrected"]).copy()
    b = pd.cut(d["mean_lat"], bins=bins, include_lowest=True)
    rows = []
    for interval, g in d.groupby(b, observed=False):
        mid = float(interval.mid) if hasattr(interval, "mid") else np.nan
        n = int(g["drift_deg_per_day_corrected"].notna().sum())
        med = float(g["drift_deg_per_day_corrected"].median())
        mad = float((g["drift_deg_per_day_corrected"] - med).abs().median())
        raw = float(g["drift_deg_per_day"].median())
        row = {"lat_mid": mid, "n_tracks": int(len(g)), "n_with_slope": n,
               "drift_median_raw": raw,
               "drift_median_corrected": med, "drift_mad": mad,
               "drift_median_err": (1.4826 * mad / np.sqrt(n)
                                    if n > 1 else float("nan")),
               "correction_applied": raw - med}
        for law in laws:
            row[f"pred_{law}"] = float(rotation.carrington_drift(mid, law))
        rows.append(row)
    return pd.DataFrame(rows)


def separation_context(lats=(0.0, 10.0, 20.0, 30.0, 40.0)) -> pd.DataFrame:
    """How far apart the laws are, beside how large the systematic was.

    The point W5 made for W6, as a table rather than a sentence: a comparison
    is only separable where the laws differ by more than what remains of the
    instrument.  ``allen`` is listed because W5 listed it, NOT because it is a
    sunspot law -- sunpy documents it as Allen's *Astrophysical Quantities*,
    and calling it a sunspot rate without re-reading a sunspot paper would
    repeat defect D24 exactly.
    """
    lat = np.asarray(lats, dtype=float)
    out = pd.DataFrame({"lat": lat})
    for law in rotation.available_laws():
        out[law] = rotation.carrington_drift(lat, law)
    if "allen" in out.columns and "howard" in out.columns:
        out["allen_minus_howard"] = out["allen"] - out["howard"]
    out["allen_is_a_sunspot_law"] = False       # defect D24, carried in data
    return out
