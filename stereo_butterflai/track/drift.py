"""Each track's OWN rotation rate: measured, reported, never fed back.

THIS IS AN OUTPUT.  :mod:`stereo_butterflai.track.rotation` holds the
pre-registered laws the tracker predicts with; this module measures what the
tracks actually did.  The two must never meet.  Feeding a measured rate back
into prediction would be fitting the rotation law to the data the longitude
statistic is then computed on -- the 2003 error named in hard rule 7, and a
2025 review states flatly that nest identification "is sensitive to the
rotation rate assumed".  ``rotation.py`` therefore does not import this module,
``verify_w5.py`` reads the source to check that it still does not, and
``preregistered.tracker.drift`` says so in the hashed config.

WHY IT IS WORTH MEASURING AT ALL
--------------------------------
Three payoffs, and the first is the one W5 could not otherwise have:

1. **It is the only external-truth check available on the real data.**  There
   is no ground truth for tracks of real active regions.  But the Sun's
   surface differential rotation is known independently, so "do tens of
   thousands of tracks reproduce the published profile?" is a known-answer
   question about a quantity nobody labelled.  A tracker that stitches noise
   together cannot pass it.
2. **It is OUTLINE W10(ii)'s mechanism discriminator**, which that section
   says comes nearly free: Rossby waves give a specific non-rotational
   latitude dependence, a dynamo wave gives latitude independence, giant cells
   give a deep rotation rate, and nests give the surface rate at each nest's
   latitude.
3. **It is the per-object covariate W6 needs** to ask whether an EUV envelope
   containing a sunspot group drifts at a sunspot-like rate or at the
   magnetic-feature rate `howard` was fitted to.

WHERE THAT COMPARISON IS EVEN POSSIBLE, STATED WITH THE NUMBER.  At the
equator ``allen`` and ``howard`` differ by **0.114 deg/day**; by |lat| 30 they
agree to **0.01 deg/day** and by |lat| 40 to 0.06.  The sunspot-versus-plage
question is therefore an EQUATORIAL measurement, and looking for it at mid
latitudes is looking where the laws do not differ.  Note also that none of the
four pre-registered laws is citeable to a sunspot paper -- ``allen`` is the
two-term form conventionally used for sunspot tracking, but sunpy documents it
only as "Allen's *Astrophysical Quantities*".  Defect **D24** is exactly this
shape, so W5 labels it as sunpy does and leaves any sunspot-rate claim to a
workstream that has re-read a sunspot paper first.

TWO MEASUREMENT HAZARDS, BOTH HANDLED HERE
------------------------------------------
* **Longitude is circular.**  A track at |lat| 40 drifts -1.05 deg/day and
  will cross Carrington 0/360 inside two months.  The series is unwrapped with
  cumulative :func:`grid.lon_delta`, never raw subtraction, so a seam crossing
  is a step of a few tenths of a degree rather than 360.
* **A merge teleports a centroid.**  When an envelope absorbs a neighbour its
  centroid jumps by half the separation, which is not rotation.  The fit is
  therefore run on ``strict``-policy tracks (``preregistered.tracker.drift_policy``),
  which contain no internal merge or split by construction; ``dominant_parent``
  is run beside it as a sensitivity, where that jump is present and visible.

NO MINIMUM-SPAN CUT.  A short track gives a noisy slope, not a wrong one.
Rather than invent a tuned threshold, every fit carries its own standard error
and the profile is inverse-variance weighted, with the span distribution
reported beside it.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .. import grid
from . import rotation

__all__ = ["unwrap_lon", "fit_drift", "track_drifts", "drift_profile",
           "law_predictions", "confound_table", "DRIFT_COLUMNS"]

DRIFT_COLUMNS = ("track_id", "policy", "drift_deg_per_day", "drift_err",
                 "drift_n", "drift_span_days", "drift_rms_deg", "mean_lat")


def unwrap_lon(lon) -> np.ndarray:
    """Cumulative :func:`grid.lon_delta`, so a seam crossing is a small step.

    ``lon_delta(a, b)`` is the signed shortest angle from ``b`` to ``a`` in
    (-180, 180].  Summing it along the series reconstructs a continuous
    longitude that a straight line can be fitted to.  Raw ``np.diff`` would
    read a crossing at 0/360 as a 360 deg jump and the slope would be the
    cadence, not the Sun.
    """
    lon = np.asarray(lon, dtype=float)
    if lon.size == 0:
        return lon
    step = grid.lon_delta(lon[1:], lon[:-1])
    return np.concatenate([[lon[0]], lon[0] + np.cumsum(step)])


def fit_drift(t_days, lon) -> dict:
    """Ordinary least squares slope of unwrapped longitude on time.

    Returns the slope in deg/day, its standard error (NaN below three points,
    where the residual has no degrees of freedom), the point count, the span
    and the residual rms.  The rms matters: a track whose longitude wanders is
    not drifting linearly, and a slope quoted without it would look like a
    rotation rate.
    """
    t = np.asarray(t_days, dtype=float)
    y = unwrap_lon(lon)
    n = int(t.size)
    out = {"drift_deg_per_day": np.nan, "drift_err": np.nan, "drift_n": n,
           "drift_span_days": float(t.max() - t.min()) if n else np.nan,
           "drift_rms_deg": np.nan}
    if n < 2:
        return out
    tc = t - t.mean()
    sxx = float(np.dot(tc, tc))
    if sxx <= 0:
        return out
    slope = float(np.dot(tc, y - y.mean()) / sxx)
    resid = y - (y.mean() + slope * tc)
    out["drift_deg_per_day"] = slope
    out["drift_rms_deg"] = float(np.sqrt(np.mean(resid ** 2)))
    if n > 2:
        s2 = float(np.dot(resid, resid) / (n - 2))
        out["drift_err"] = float(np.sqrt(s2 / sxx))
    return out


def track_drifts(nodes: pd.DataFrame, frames: pd.DataFrame, *,
                 policy: str, laws: tuple[str, ...] = ()) -> pd.DataFrame:
    """One drift fit per track, plus each law's PREDICTION at its mean latitude.

    The predicted columns are written here so that W6's sunspot-versus-plage
    comparison is a column subtraction rather than a re-derivation -- one
    fewer place for a rotation rate to be recomputed slightly differently.
    They are predictions **about** the track, never inputs **to** it.
    """
    frames = frames.reset_index(drop=True)
    # tz-aware -> `.to_numpy()` gives an OBJECT array of Timestamps, not
    # datetime64, and subtracting one from it raises.  Going through
    # total_seconds keeps the conversion tz-safe and dtype-explicit.
    t = pd.to_datetime(frames["t_obs"], utc=True)
    t_days = (t - t.iloc[0]).dt.total_seconds().to_numpy() / 86400.0

    rows = []
    for tid, g in nodes.sort_values(["track_id", "pos"]).groupby("track_id",
                                                                sort=True):
        pos = g["pos"].to_numpy(dtype=int)
        area = g["area_deg2"].to_numpy(dtype=float)
        fit = fit_drift(t_days[pos], g["lon"].to_numpy())
        rows.append({"track_id": int(tid), "policy": str(policy),
                     "mean_lat": float(np.average(g["lat"].to_numpy(),
                                                  weights=area)),
                     **fit})
    out = pd.DataFrame(rows, columns=list(DRIFT_COLUMNS))
    for law in laws:
        out[f"pred_{law}"] = rotation.carrington_drift(
            out["mean_lat"].to_numpy(), law)
    return out


def law_predictions(lat_deg, laws: tuple[str, ...] | None = None
                    ) -> pd.DataFrame:
    """Each pre-registered law's Carrington-frame drift on a latitude grid."""
    laws = tuple(laws or rotation.available_laws())
    lat = np.asarray(lat_deg, dtype=float)
    out = {"lat": lat}
    for law in laws:
        out[law] = rotation.carrington_drift(lat, law)
    return pd.DataFrame(out)


def drift_profile(drifts: pd.DataFrame, bins: np.ndarray,
                  laws: tuple[str, ...] | None = None) -> pd.DataFrame:
    """Measured drift against latitude, inverse-variance weighted, with counts.

    Both an inverse-variance weighted mean (over fits that have an error bar)
    and a plain median (over all fits) are reported.  They answer different
    questions -- the first is the best estimate, the second is immune to a
    handful of very long tracks dominating -- and quoting only one of them
    would hide whichever disagreed.
    """
    laws = tuple(laws or rotation.available_laws())
    d = drifts.dropna(subset=["drift_deg_per_day"]).copy()
    b = pd.cut(d["mean_lat"], bins=bins, include_lowest=True)
    rows = []
    for interval, g in d.groupby(b, observed=False):
        mid = float(interval.mid) if hasattr(interval, "mid") else np.nan
        ok = g.dropna(subset=["drift_err"])
        ok = ok[ok["drift_err"] > 0]
        if len(ok):
            w = 1.0 / ok["drift_err"].to_numpy() ** 2
            mean = float(np.average(ok["drift_deg_per_day"].to_numpy(),
                                    weights=w))
            err = float(np.sqrt(1.0 / w.sum()))
        else:
            mean, err = np.nan, np.nan
        # THE MEDIAN IS THE ESTIMATOR OF RECORD, AND THE WEIGHTED MEAN IS NOT.
        # A tracked region lives a median 1.5 days here, so most fits have
        # three or four points, and the formal OLS slope error is then wildly
        # unreliable: its 1st percentile is 0.0165 deg/day against a median
        # of 0.469, so a handful of fits whose residuals happen to be near
        # zero take weights of order 1/0.0165**2 and swamp their latitude
        # bin.  Measured, not feared -- inverse-variance weighting made
        # neighbouring bins disagree by 3 deg/day with error bars of 0.005,
        # while the median gives a smooth profile symmetric in latitude.
        # Both are published; the median is what the profile means.
        med = float(g["drift_deg_per_day"].median())
        mad = float((g["drift_deg_per_day"] - med).abs().median())
        n_fin = int(g["drift_deg_per_day"].notna().sum())
        row = {"lat_mid": mid, "n_tracks": int(len(g)),
               "n_with_err": int(len(ok)), "n_with_slope": n_fin,
               "drift_median": med, "drift_mad": mad,
               # 1.4826 * MAD is the Gaussian-consistent sigma; / sqrt(n)
               # makes it the standard error of the median, near enough.
               "drift_median_err": (1.4826 * mad / np.sqrt(n_fin)
                                    if n_fin > 1 else float("nan")),
               "drift_wmean": mean, "drift_wmean_err": err}
        for law in laws:
            row[f"pred_{law}"] = float(rotation.carrington_drift(mid, law))
        rows.append(row)
    return pd.DataFrame(rows)


def confound_table(drifts: pd.DataFrame, *, by: str, bins: np.ndarray,
                   law: str | None = None) -> pd.DataFrame:
    """Drift RESIDUAL against a viewing covariate -- the instrumental check.

    A detected footprint is eroded at the limb, so its centroid creeps toward
    disk centre.  That is apparent motion locked to the observers, and the
    observers circulate in Carrington longitude at exactly the Carrington rate
    -- hazard H1's period.  If the residual from the pre-registered law
    depends on mean mu to the winning observer, or on how much of the track was
    seen from the near side, part of the measured profile is the instrument
    and the report must say so.
    """
    law = law or rotation.tracker_law()
    d = drifts.dropna(subset=["drift_deg_per_day", by]).copy()
    pred = rotation.carrington_drift(d["mean_lat"].to_numpy(), law)
    d["residual"] = d["drift_deg_per_day"].to_numpy() - pred
    b = pd.cut(d[by], bins=bins, include_lowest=True)
    g = d.groupby(b, observed=False)["residual"]
    out = pd.DataFrame({"n": g.size(), "residual_median": g.median(),
                        "residual_mean": g.mean(), "residual_std": g.std()})
    out["residual_err"] = out["residual_std"] / np.sqrt(out["n"].where(out["n"] > 0))
    out = out.reset_index().rename(columns={by: "bin"})
    # A pandas Interval category cannot be written to parquet, and a table
    # that cannot be written is not a measurement.  The edges are kept as
    # plain numbers, which is also what a reader needs to plot it.
    iv = out.pop("bin")
    out.insert(0, "bin_lo", [float(x.left) for x in iv])
    out.insert(1, "bin_hi", [float(x.right) for x in iv])
    out.insert(2, "bin_mid", (out["bin_lo"] + out["bin_hi"]) / 2.0)
    out.insert(3, "covariate", str(by))
    return out
