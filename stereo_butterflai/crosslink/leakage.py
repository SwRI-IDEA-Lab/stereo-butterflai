"""W6 stage 5: does the sunspot-likelihood score leak the observer's geometry?

**The hazard, in one sentence.**  The score can only be TRAINED where KMAS can
see, the near side *is* the Earth-facing hemisphere, and that hemisphere
rotates in Carrington longitude at exactly the Carrington rate -- hazard H1's
period, and the period Headline B targets.  Applying the score everywhere is
therefore extrapolation along a coordinate that rotates at exactly the period
under test.

OUTLINE section 4 W6(c) makes three mitigations mandatory.  As a covariate
rather than a cut the hazard is testable instead of silent -- "but it still
has to be tested", and this module is the test.

1.  **Condition on emission angle to the WINNING observer, never on distance
    from the sub-Earth point.**  A far-side object at STEREO-A disk centre is
    seen under *better* geometry than a near-side object at Earth's limb;
    OUTLINE calls getting this backwards "the whole failure mode".  Structural
    here -- ``mu_to_winner`` is the only covariate this module accepts -- and
    ``verify_w6.py`` reads the source to check nothing conditions on
    ``lon_minus_l0`` instead.

2.  **Validate on near-limb near-side objects**, the closest available proxy
    for far-side viewing conditions, and report calibration as a function of
    emission angle.  :func:`near_limb_calibration`.

3.  **Test for leakage explicitly:** after conditioning on emission angle,
    does the score distribution still depend on ``longitude - L0``?
    :func:`leakage_profile`, scored with the SAME machinery as W3's gate, W4's
    upgrade and W5's events -- ``observer_frame_longitude`` ->
    ``profile_by_rotation`` -> ``gate_statistic`` -- so the number is directly
    comparable to 0.60% (all detections) and 14.92% (births).

**IT DECIDES NOTHING.**  Every row carries ``decides = False``.  The
pre-registered gate was stated on detection counts and its verdict is settled;
re-scoring a different quantity against ``gate_max_sigma`` would be a second
bite at a pre-registered criterion (conventions section 9).  This is a
selection effect handed to W9, exactly as W5 handed on the event-longitude
table and W4 handed on the sigma threshold's activity dependence.

**Conditioning is done by residual, not by subsetting.**  Splitting into mu
bins and testing inside each one throws away most of the statistics and makes
the answer depend on the binning.  Instead the score's mu dependence is
removed by subtracting the per-bin median, and the RESIDUAL is profiled in
observer-frame longitude.  A residual that still carries m = 3 is leakage the
mu conditioning could not absorb, which is the question as asked.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from ..photometry import gate

__all__ = ["LEAKAGE_COLUMNS", "residualise_on_mu", "leakage_profile",
           "near_limb_calibration"]

#: `frac_m_ref` precedes `frac_m` deliberately: it is the one to quote
#: (defect D34), and the order a reader meets them in is part of the guard.
LEAKAGE_COLUMNS = ("quantity", "n", "frac_m_ref", "frac_m", "reference_mean",
                   "amp_m", "mean_bin", "sigma_shuffle", "p_shuffle",
                   "null_amp_mean", "null_amp_sd", "n_rotations", "decides")


def residualise_on_mu(score: np.ndarray, mu: np.ndarray, *,
                      bins: np.ndarray) -> np.ndarray:
    """Score with its emission-angle dependence removed, by bin median.

    The MEDIAN, not the mean: the score is a probability bounded in [0, 1] and
    its per-bin distribution is skewed, so a mean would be dragged by the tail
    and leave a mu-dependent residual behind -- which is precisely what this
    function exists to remove.  It is also the estimator defect D28 argues for
    wherever a few points decide a bin.
    """
    s = np.asarray(score, dtype=float)
    m = np.asarray(mu, dtype=float)
    out = s.copy()
    idx = np.digitize(m, bins) - 1
    for b in np.unique(idx):
        sel = idx == b
        if sel.sum() < 2:
            continue
        out[sel] = s[sel] - np.nanmedian(s[sel])
    return out


def leakage_profile(values: np.ndarray, lon: np.ndarray, l0: np.ndarray,
                    rotation: np.ndarray, *, n_bins: int = 36,
                    mode: int = 3, n_shuffle: int = 400,
                    seed: int = 6,
                    reference_mean: float | None = None
                    ) -> tuple[dict, pd.DataFrame]:
    """Profile a per-track QUANTITY in observer-frame longitude, and score it.

    ``values`` is averaged into the longitude bins rather than counted, so
    the statistic answers "is the SCORE three-lobed" and not "are the TRACKS
    three-lobed" -- the latter is W5's measurement and is already reported.

    **THE POISSON FLOOR DOES NOT APPLY HERE, AND IS NOT USED (defect D30).**
    ``gate.gate_statistic``'s ``sigma_poisson`` is ``amp_m / sqrt(N/n_bins)``,
    which is the sd of a COUNT in a bin.  This profile's bin value is a mean
    probability of order 0.1, so that square root is the square root of a
    probability and means nothing: fed a mean score it returned 0.015 sigma
    for a 7% modulation, a reassuring number with no content.  The amplitude
    ``frac_m`` is the measurement; its significance comes from a SHUFFLE NULL
    instead.

    The null destroys longitude structure and preserves everything else: the
    observer-frame longitudes are permuted WITHIN each rotation, so the score
    distribution, the per-rotation track counts and the occupancy of each bin
    all survive and only the pairing of score to longitude is broken.  That
    is the same logic as W9's aperture-preserving null, at one-statistic
    scale.

    Returns ``(statistic, per-bin profile)``.  ``frac_m`` is the mode's
    amplitude as a fraction of the profile mean.

    **``frac_m`` IS NOT COMPARABLE ACROSS A RESIDUALISATION (defect D34).**
    It divides by ``mean_bin``, the profile's own level, and
    :func:`residualise_on_mu` moves that level: subtracting a per-bin MEDIAN
    from a bounded, heavily skewed score leaves a residual whose mean is the
    distribution's mean-minus-median -- its skew -- and not a profile level
    at all.  For ``strict`` the amplitude rises 15.3% while the denominator
    falls 31.4%, so ``frac_m`` reads 8.33% -> 14.00% where a common
    denominator gives 8.33% -> 9.60%; for ``dominant_parent`` the published
    3.52% -> 4.10% is a 0.4% move in the amplitude and nothing else.  Pass
    ``reference_mean`` -- the RAW profile's ``mean_bin`` -- to get
    ``frac_m_ref`` on a fixed denominator, and compare THAT.  ``amp_m`` and
    ``sigma_shuffle`` are computed before any division and are unaffected.

    Never place a residual ``frac_m`` beside a count-normalised one (W5's
    births 14.92%, all detections 0.60%): those divide by a mean count per
    bin, which is a level.
    """
    v = np.asarray(values, dtype=float)
    ok = np.isfinite(v)
    v = v[ok]
    lon = np.asarray(lon, dtype=float)[ok]
    l0 = np.asarray(l0, dtype=float)[ok]
    rotation = np.asarray(rotation)[ok]
    if v.size < n_bins:
        raise ValueError(f"only {v.size} values for {n_bins} bins")

    rel = gate.observer_frame_longitude(lon, l0)
    edges = np.linspace(0.0, 360.0, int(n_bins) + 1)
    idx = np.clip(np.digitize(rel, edges) - 1, 0, int(n_bins) - 1)

    def _amp(bin_idx: np.ndarray) -> tuple[float, float, np.ndarray]:
        tot = np.bincount(bin_idx, weights=v, minlength=n_bins)
        occ = np.bincount(bin_idx, minlength=n_bins).astype(float)
        with np.errstate(invalid="ignore", divide="ignore"):
            prof = np.where(occ > 0, tot / occ, np.nan)
        mean = float(np.nanmean(prof))
        dev = np.nan_to_num(prof - mean)
        spec = np.abs(np.fft.rfft(dev)) * 2.0 / n_bins
        a = float(spec[mode]) if mode < spec.size else float("nan")
        return a, mean, prof

    amp, mean_bin, prof = _amp(idx)

    rng = np.random.default_rng(seed)
    rots = np.unique(rotation)
    null = np.empty(int(n_shuffle), dtype=float)
    for k in range(int(n_shuffle)):
        shuf = idx.copy()
        for r in rots:
            m = rotation == r
            shuf[m] = rng.permutation(idx[m])
        null[k], _, _ = _amp(shuf)
    nmu, nsd = float(null.mean()), float(null.std(ddof=1))

    st = {
        "n": float(v.size), "n_bins": float(n_bins),
        "n_rotations": float(rots.size), "mean_bin": mean_bin,
        "amp_m": amp, "frac_m": amp / mean_bin if mean_bin else np.nan,
        "null_amp_mean": nmu, "null_amp_sd": nsd,
        "sigma_shuffle": (amp - nmu) / nsd if nsd else np.nan,
        "p_shuffle": float((null >= amp).mean()),
    }
    if reference_mean is not None:
        # On a FIXED denominator, so two rows of the same table can be
        # compared.  Added only when asked for, so no stored product moves.
        st["frac_m_ref"] = (amp / float(reference_mean)
                            if reference_mean else float("nan"))
        st["reference_mean"] = float(reference_mean)
    table = pd.DataFrame({
        "bin_centre": 0.5 * (edges[:-1] + edges[1:]),
        "n": np.bincount(idx, minlength=n_bins).astype(float),
        "mean_value": prof,
    })
    return st, table


def near_limb_calibration(df: pd.DataFrame, *, mu_max: float) -> dict:
    """MITIGATION 2: how the score behaves where the viewing is worst.

    Near-limb near-side objects are the only population observed under
    far-side-like geometry AND labelled by KMAS, so they are the only place
    the far-side extrapolation can be checked at all.  A score whose
    calibration gap widens toward the limb is one that will be wrong on the
    far side in a direction this measures.
    """
    d = df.dropna(subset=["score", "mu_centroid_mean"])
    if not len(d):
        return {"n_near_limb": 0}
    limb = d.loc[d["mu_centroid_mean"] <= float(mu_max)]
    disc = d.loc[d["mu_centroid_mean"] > float(mu_max)]

    def _pack(g, tag):
        if not len(g):
            return {f"{tag}_n": 0}
        return {f"{tag}_n": int(len(g)),
                f"{tag}_mean_score": float(g["score"].mean()),
                f"{tag}_observed_rate": float(g["has_kmas_group"].mean()),
                f"{tag}_calibration_gap": float(
                    g["score"].mean() - g["has_kmas_group"].mean())}

    out = {"mu_max": float(mu_max), **_pack(limb, "near_limb"),
           **_pack(disc, "disc")}
    if out.get("near_limb_n") and out.get("disc_n"):
        out["gap_widening_toward_limb"] = (
            out["near_limb_calibration_gap"] - out["disc_calibration_gap"])
    return out
