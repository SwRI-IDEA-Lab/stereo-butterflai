"""The nulls that keep a series' autocorrelation.

Arm B's 6-hour negative tail is scored against these, so what is guarded
here is not the code's shape but the three properties the conclusion rests
on:

* each null does what its name claims to the autocorrelation -- the epoch
  shuffle destroys it, the circular shift and the phase randomisation keep
  it, the block permutation keeps it out to its block length;
* the circular null is EXHAUSTIVE, because sampling 499 of the 8 shifts a
  9-epoch series has would report 1-in-500 evidence for 1-in-9 evidence;
* and, on synthetic series built to have NO relationship, the epoch shuffle
  is anti-conservative exactly where the probe says it is while the
  phase-randomised null is not.  That last test is the argument itself, run
  on data whose answer is known.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.stats import rankdata as scipy_rankdata
from scipy.stats import spearmanr

from stereo_butterflai.detect import surrogates as S


def ar1(n, rho, rng):
    """An AR(1) series: autocorrelated, and related to nothing else."""
    e = rng.normal(size=n)
    y = np.empty(n)
    y[0] = e[0]
    for i in range(1, n):
        y[i] = rho * y[i - 1] + np.sqrt(1 - rho * rho) * e[i]
    return y


def test_rankdata_matches_scipy_with_and_without_ties():
    rng = np.random.default_rng(3)
    for x in (rng.normal(size=25),
              np.array([1.0, 1.0, 2.0, 3.0, 3.0, 3.0, 4.0]),
              rng.integers(0, 3, size=20).astype(float),
              np.zeros(6)):
        assert np.allclose(S.rankdata(x), scipy_rankdata(x)), x
    m = rng.normal(size=(7, 15))
    assert np.allclose(S.rankdata(m),
                       np.vstack([scipy_rankdata(r) for r in m]))


def test_rank_corr_many_is_spearman():
    """The observed value and the null must come from ONE estimator."""
    rng = np.random.default_rng(11)
    a, b = rng.normal(size=40), rng.normal(size=40)
    got = S.rank_corr_many(S.rankdata(a), S.rankdata(b))[0]
    assert np.isclose(got, spearmanr(a, b).statistic)
    many = rng.normal(size=(6, 40))
    got = S.rank_corr_many(S.rankdata(many), S.rankdata(b))
    want = [spearmanr(r, b).statistic for r in many]
    assert np.allclose(got, want)


@pytest.mark.parametrize("name,keeps", [("epoch", False), ("circular", True),
                                        ("ft", True)])
def test_each_null_does_what_its_name_claims(name, keeps):
    """The defining property, asserted rather than described."""
    rng = np.random.default_rng(5)
    y = ar1(256, 0.9, rng)
    obs = S.lag1_autocorr(y)
    assert obs > 0.8
    sur = S.SURROGATES[name](y, 40, rng)
    got = np.median([S.lag1_autocorr(s) for s in sur])
    if keeps:
        assert got > 0.7 * obs, f"{name} lost the autocorrelation: {got:.3f}"
    else:
        assert abs(got) < 0.2, f"{name} kept it: {got:.3f}"


def test_the_block_null_sits_between_the_other_two():
    """Block length is the dial between an epoch shuffle and a shift."""
    rng = np.random.default_rng(6)
    y = ar1(256, 0.9, rng)
    got = [np.median([S.lag1_autocorr(s)
                      for s in S.block_shuffle(y, 30, rng, b)])
           for b in (1, 4, 32)]
    assert got[0] < got[1] < got[2], got
    assert got[0] < 0.2 and got[2] > 0.7 * S.lag1_autocorr(y)


def test_the_circular_null_is_exhaustive_not_sampled():
    """D30's shape: a null with more draws than it has distinct values.

    Drawing 499 of the 8 shifts a 9-epoch series has does not add
    information, but the empirical p divides by 499 as if it did -- so a run
    beating all 8 scores p = 0.002 where the evidence is 1 in 9.  The first
    version did that, and the probe's own calibration table caught it:
    p < 0.05 for 10.9% of runs where a correct null gives 5%.
    """
    rng = np.random.default_rng(9)
    y = ar1(10, 0.8, rng)
    s = S.circular_shift(y, 499, rng)
    assert s.shape[0] == y.size - 1, "asked for more shifts than exist"
    assert len({tuple(r) for r in s}) == y.size - 1, "shifts must be distinct"
    s = S.circular_shift(y, 4, rng)
    assert s.shape[0] == 4 and len({tuple(r) for r in s}) == 4


def test_tail_pvalue_carries_the_plus_one_and_cannot_return_zero():
    null = np.arange(100.0)
    assert S.tail_pvalue(-1.0, null, "left") == pytest.approx(1 / 101)
    assert S.tail_pvalue(200.0, null, "right") == pytest.approx(1 / 101)
    assert S.tail_pvalue(200.0, null, "left") == pytest.approx(1.0)
    assert np.isnan(S.tail_pvalue(np.nan, null))


def test_on_UNRELATED_autocorrelated_series_the_epoch_null_over_rejects():
    """The probe's whole argument, on data whose answer is known.

    Two AR(1) series drawn independently have NO relationship, so a correct
    null must return p < 0.05 for about 5% of pairs.  The epoch shuffle does
    not, because it compares a smooth series against a jagged one; the
    phase-randomised null does.  If this ever stops holding, section 5.2 of
    the note is wrong and should be re-run, not patched.
    """
    rng = np.random.default_rng(2026)
    n_pairs, n = 400, 40
    hits = {"epoch": 0, "ft": 0}
    for _ in range(n_pairs):
        a, b = ar1(n, 0.85, rng), ar1(n, 0.85, rng)
        rb = S.rankdata(b)
        obs = float(S.rank_corr_many(S.rankdata(a), rb)[0])
        for name in hits:
            sur = S.SURROGATES[name](a, 199, rng)
            null = S.rank_corr_many(S.rankdata(sur), rb)
            if S.tail_pvalue(obs, null, "two") < 0.05:
                hits[name] += 1
    r_epoch = hits["epoch"] / n_pairs
    r_ft = hits["ft"] / n_pairs
    assert r_epoch > 0.12, (
        f"the epoch shuffle should over-reject badly here, got {r_epoch:.3f}")
    assert r_ft < 0.10, (
        f"the phase-randomised null should be near nominal, got {r_ft:.3f}")
    assert r_ft < r_epoch / 2


# ------------------------------------------------- D34: the denominator trap

def test_a_fractional_amplitude_is_not_comparable_across_a_residualisation():
    """D34, as arithmetic rather than as a warning.

    `frac_m` divides by the profile's own level, and `residualise_on_mu`
    subtracts a per-bin MEDIAN from a bounded, skewed score -- so the
    residual's mean is the distribution's mean-minus-median, its skew, and
    not a level. The published W6 move 8.33% -> 14.00% is mostly that
    denominator: on a fixed one it is 8.33% -> 9.60%.
    """
    from stereo_butterflai.crosslink import leakage as LK

    rng = np.random.default_rng(4)
    n = 4000
    score = rng.beta(0.6, 4.0, size=n)              # bounded and skewed
    mu = rng.uniform(0.2, 1.0, size=n)
    bins = np.linspace(0.0, 1.0, 9)
    resid = LK.residualise_on_mu(score, mu, bins=bins)

    assert np.isclose(np.median(resid), 0.0, atol=0.02), \
        "residualising by the median must centre the MEDIAN, not the mean"
    assert resid.mean() > 0.5 * (score.mean() - np.median(score)), \
        "the residual's MEAN survives as the distribution's skew"
    assert resid.mean() < score.mean(), \
        "so dividing by it inflates any fractional amplitude"


def test_leakage_profile_offers_a_fixed_denominator_and_changes_nothing():
    """`reference_mean` is opt-in: the default output must be untouched.

    A diagnostic may not move a stored W6 product. The guard is that the
    extra keys appear only when asked for, and that nothing else does.
    """
    from stereo_butterflai.crosslink import leakage as LK

    rng = np.random.default_rng(8)
    n = 3000
    lon = rng.uniform(0, 360, size=n)
    l0 = rng.uniform(0, 360, size=n)
    rot = rng.integers(0, 20, size=n)
    v = rng.beta(0.6, 4.0, size=n)

    a, ta = LK.leakage_profile(v, lon, l0, rot, n_shuffle=30, seed=1)
    b, tb = LK.leakage_profile(v, lon, l0, rot, n_shuffle=30, seed=1,
                               reference_mean=0.5)
    assert "frac_m_ref" not in a and "reference_mean" not in a, \
        "the default output must not grow new keys"
    assert set(b) - set(a) == {"frac_m_ref", "reference_mean"}
    for k in a:
        assert a[k] == b[k] or (np.isnan(a[k]) and np.isnan(b[k])), k
    assert np.isclose(b["frac_m_ref"], b["amp_m"] / 0.5)
    assert ta.equals(tb)


def test_the_restated_table_puts_the_comparable_column_first():
    """D34's restatement, pinned at the schema.

    `frac_m_ref` is the column to quote and `frac_m` is kept beside it --
    a measurement is not deleted for being the wrong one, which is the rule
    `survived_transit` set under D26. Both must be present, and the
    comparable one must come first, because the order a reader meets them
    in is part of the guard.
    """
    from stereo_butterflai.crosslink.leakage import LEAKAGE_COLUMNS

    assert "frac_m_ref" in LEAKAGE_COLUMNS, "the restated column is gone"
    assert "frac_m" in LEAKAGE_COLUMNS, "the superseded column was deleted"
    assert (LEAKAGE_COLUMNS.index("frac_m_ref")
            < LEAKAGE_COLUMNS.index("frac_m")), \
        "frac_m_ref must precede frac_m: it is the one to quote"


def test_a_raw_row_is_unmoved_by_being_given_its_own_denominator():
    """The restatement must not restate the row that sets the scale.

    `frac_m_ref` on the raw profile is `frac_m` on the raw profile, by
    construction -- if that ever stops holding, the two columns are no
    longer a before/after pair and the table says something else.
    """
    from stereo_butterflai.crosslink import leakage as LK

    rng = np.random.default_rng(11)
    n = 2500
    lon = rng.uniform(0, 360, size=n)
    l0 = rng.uniform(0, 360, size=n)
    rot = rng.integers(0, 15, size=n)
    v = rng.beta(0.6, 4.0, size=n)

    st, _ = LK.leakage_profile(v, lon, l0, rot, n_shuffle=20, seed=3)
    st2, _ = LK.leakage_profile(v, lon, l0, rot, n_shuffle=20, seed=3,
                                reference_mean=st["mean_bin"])
    assert np.isclose(st2["frac_m_ref"], st["frac_m"])


def test_the_binned_matcher_is_bit_identical_to_the_scan_it_replaced():
    """A speed-up may not be a change of answer.

    `calibrate_splitting_rule.matched_control` bins the control on
    (separation, mu) because the pairwise scan is O(n_signal x n_control)
    and does not finish at 143k x 160k.  Bins of exactly one tolerance mean
    every match lies in one of 3 x 3 neighbouring bins, so the candidate
    set is EXACT -- and sorting the candidates makes the random draw
    reproducible too.  This asserts both.
    """
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "pipelines"))
    import pandas as pd
    import calibrate_splitting_rule as C

    rng = np.random.default_rng(5)
    n, m = 400, 3000
    sig = pd.DataFrame({"sep_deg": rng.uniform(2, 40, n),
                        "mu_a": rng.uniform(0.3, 1.0, n),
                        "mu_b": rng.uniform(0.3, 1.0, n)})
    de = pd.DataFrame({"sep_deg": rng.uniform(2, 40, m),
                       "mu_a": rng.uniform(0.3, 1.0, m),
                       "mu_b": rng.uniform(0.3, 1.0, m),
                       "d": rng.gamma(2.0, 8.0, m)})
    kw = dict(sep_tol=1.5, mu_tol=0.05, seed=11, stat="d")
    fast = C.matched_control(sig, de, **kw)
    slow = C._matched_slow(sig, de, **kw)
    assert fast.size == slow.size > 50
    assert np.array_equal(fast, slow), "the binned matcher changed the answer"
