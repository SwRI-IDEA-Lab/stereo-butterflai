"""W6 stage 4: the sunspot-likelihood score -- a COVARIATE, never a cut.

``P(has sunspot group | EUV track features)``, fitted on the matched near-side
population and attached to **every** EUV track, near side and far.  OUTLINE
section 0 fixes its use: "in analysis as a weight or a stratification variable
-- 'repeat the measurement in score quintiles' -- never as a cut", and
``preregistered.crosslink.score.may_select`` is validated false.

**Per track, because W6 runs after tracking** (OUTLINE section 7): every
judgement is made on a whole track rather than one frame.

**Exposure is a FEATURE, and that is the design** (PI decision Q3,
2026-12-16).  A track that spent two frames on the near side had two chances
to be matched; one that spent forty had forty.  Without ``n_near_side_nodes``
in the model the first is scored spotless for lack of chances rather than for
lack of spots, and the score then measures visibility -- which rotates at the
Carrington rate, which is hazard H1's period, which is the one thing this
project cannot afford a covariate to secretly be.

**Out of sample by Carrington-rotation parity, not by a random row split.**
Rows inside one track are not independent, so a random split puts the same
region on both sides of the fold boundary and leaks the answer.  This is
W3b's guard 2 -- ``split_sample: carrington_rotation_parity``, which put 0 of
50 rotations in a position to see their own half -- applied one workstream
later for the same reason.

**The model is plain logistic regression on standardised features.**  Not
because it is the best classifier available, but because the score is a
covariate whose calibration has to be readable against emission angle: a
model whose coefficients can be printed is one whose leakage can be argued
about.  A stronger learner would buy accuracy the analysis does not spend and
cost the interpretability it does.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

__all__ = ["FEATURE_HELP", "SCORE_COLUMNS", "build_features", "fit_score",
           "calibration_by", "quintiles"]

#: Why each pre-registered feature is in the model.  Printed by the stage, so
#: a reader of the log sees the reasoning and not only the coefficients.
FEATURE_HELP = {
    "n_near_side_nodes": "EXPOSURE -- how many chances the track had to be matched",
    "area_peak_deg2": "a sunspot group's EUV envelope is larger",
    "area_mean_deg2": "size over the whole life, not only at peak",
    "peak_contrast_mean": "spotted regions are brighter at 304 A",
    "mean_contrast_mean": "brightness over the whole life",
    "abs_lat_mean": "the activity belts; spots are confined, plage less so",
    "lifetime_days": "spotted regions live longer",
    "growth_rate_deg2_per_day": "how fast it got to its peak",
    "compactness": "area against its own bounding box -- plage is diffuse",
}

SCORE_COLUMNS = ("set_tag", "policy", "track_id", "has_kmas_group",
                 "n_kmas_uids", "rotation_first", "fold", "score",
                 "score_quintile", "scored_out_of_sample",
                 "mu_centroid_mean", "n_near_side_nodes", "lon_first",
                 "first_pos")


def build_features(tracks: pd.DataFrame, links: pd.DataFrame, *,
                   policy: str, nodes: pd.DataFrame | None = None
                   ) -> pd.DataFrame:
    """Per-track features and the label, for one track set and one policy.

    The label is ``has_kmas_group``: true if ANY near-side epoch of the track
    contains a KMAS group (PI decision Q3).  It is computed from the
    cross-link table's ``recovered`` rows and from nothing else, so a track
    that was never on the near side is labelled false **and** carries
    ``n_near_side_nodes = 0``, which the model sees.
    """
    t = tracks.loc[tracks["policy"] == policy].copy()
    track_col = f"track_id_{policy}"

    rec = links.loc[links["recovered"].to_numpy()].dropna(subset=[track_col])
    lab = rec.groupby(rec[track_col].astype(int))["kmas_uid"].nunique()

    t["track_id"] = t["track_id"].astype(int)
    t["n_kmas_uids"] = t["track_id"].map(lab).fillna(0).astype(int)
    t["has_kmas_group"] = t["n_kmas_uids"] > 0

    # Derived features.  Each is built from columns W5 already wrote, so no
    # new measurement enters here and nothing has to be re-derived from pixels.
    life = t["lifetime_days"].to_numpy(dtype=float)
    peak = t["area_peak_deg2"].to_numpy(dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        # Growth to peak.  A single-frame track has no growth to measure, so
        # it is zero rather than infinite -- and `n_nodes` is in the model
        # through `lifetime_days`, so the distinction is not lost.
        t["growth_rate_deg2_per_day"] = np.where(life > 0, peak / life, 0.0)
        # Compactness: mean area against peak area.  A region that is briefly
        # large and mostly small is a different animal from one that holds its
        # size, and both areas are already cos(lat)-weighted.
        t["compactness"] = np.where(
            peak > 0, t["area_mean_deg2"].to_numpy(dtype=float) / peak, 0.0)
    t["abs_lat_mean"] = t["lat_mean"].abs()

    # The fold: Carrington rotation parity of the track's FIRST frame.  A
    # track belongs to exactly one fold however long it runs, which is the
    # point -- the same region may never appear on both sides.
    if nodes is not None and "rotation" in nodes.columns:
        first_rot = (nodes.dropna(subset=[track_col])
                     .sort_values("pos")
                     .groupby(nodes.dropna(subset=[track_col])[track_col]
                              .astype(int))["rotation"].first())
        t["rotation_first"] = t["track_id"].map(first_rot)
    else:
        t["rotation_first"] = np.nan
    t["fold"] = np.where(
        t["rotation_first"].notna(),
        np.where(t["rotation_first"].fillna(0).astype("int64") % 2 == 0,
                 "even", "odd"),
        "unknown")
    return t


def fit_score(feat: pd.DataFrame, features: list[str]) -> pd.DataFrame:
    """Fit on one parity half, score the OTHER, and report both directions.

    Every track is scored by a model that never saw its own rotation half, so
    ``scored_out_of_sample`` is true for every row with a known fold.  Tracks
    whose fold is unknown are scored by the model fitted on all data and
    flagged false -- they are reported, never silently mixed in.

    Returns the input frame with ``score`` and the fitted coefficients in
    ``attrs['coefficients']``.
    """
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import Pipeline
    from sklearn.preprocessing import StandardScaler

    out = feat.copy()
    X = out[features].to_numpy(dtype=float)
    X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
    y = out["has_kmas_group"].to_numpy(dtype=int)
    out["score"] = np.nan
    out["scored_out_of_sample"] = False

    def _model():
        # No explicit regularisation strength: the default is the library's
        # and pinning a number here would be a tuning knob nobody registered.
        return Pipeline([("scale", StandardScaler()),
                         ("lr", LogisticRegression(max_iter=2000))])

    coefs = {}
    for fold in ("even", "odd"):
        train = (out["fold"].to_numpy() != fold) & (out["fold"].to_numpy() != "unknown")
        test = out["fold"].to_numpy() == fold
        if train.sum() < 50 or len(np.unique(y[train])) < 2 or test.sum() == 0:
            continue
        m = _model().fit(X[train], y[train])
        out.loc[test, "score"] = m.predict_proba(X[test])[:, 1]
        out.loc[test, "scored_out_of_sample"] = True
        coefs[f"trained_on_not_{fold}"] = dict(
            zip(features, m.named_steps["lr"].coef_[0].tolist()))

    # Anything with no usable fold gets the all-data model, flagged.
    rest = out["score"].isna().to_numpy()
    if rest.any() and len(np.unique(y)) > 1:
        m = _model().fit(X, y)
        out.loc[rest, "score"] = m.predict_proba(X[rest])[:, 1]
        coefs["all_data"] = dict(zip(features,
                                     m.named_steps["lr"].coef_[0].tolist()))
    out.attrs["coefficients"] = coefs
    return out


def quintiles(score: pd.Series, n: int = 5) -> np.ndarray:
    """Score quintile, 1..n.  OUTLINE's headline robustness test runs on these.

    ``qcut`` with duplicate edges dropped: a degenerate score would otherwise
    raise rather than report that it is degenerate.
    """
    s = pd.Series(score).astype(float)
    try:
        q = pd.qcut(s.rank(method="first"), n, labels=False, duplicates="drop")
    except ValueError:
        return np.full(len(s), 1, dtype=int)
    return (np.asarray(q, dtype=float) + 1).astype(int)


def calibration_by(df: pd.DataFrame, *, by: str, bins: np.ndarray
                   ) -> pd.DataFrame:
    """Observed rate against mean score in bins of one covariate.

    MITIGATION 2, made into a table: a score that is well calibrated at disk
    centre and badly calibrated at the limb is a score that will mislead
    wherever the far side is, because the far side is where the limb is.  The
    counts travel with the fractions for the same reason recall's do.
    """
    b = pd.cut(df[by], bins=bins, include_lowest=True)
    g = df.groupby(b, observed=False)
    out = pd.DataFrame({
        "n": g.size(),
        "mean_score": g["score"].mean(),
        "observed_rate": g["has_kmas_group"].mean(),
    })
    p = out["observed_rate"]
    out["observed_err"] = np.sqrt(p * (1 - p) / out["n"].where(out["n"] > 0))
    out["calibration_gap"] = out["mean_score"] - out["observed_rate"]
    return out.reset_index().rename(columns={by: "bin"})
