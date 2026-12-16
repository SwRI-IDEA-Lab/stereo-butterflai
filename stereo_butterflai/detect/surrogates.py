"""Nulls that keep a series' own autocorrelation, and the rank machinery.

WHY THIS EXISTS.  Arm B scores each blended pair against an **epoch shuffle**:
permute the epochs within each aperture, preserving its distribution exactly
and breaking only the ordering.  That is the null W6 adopted after defect
D30, and against it the 6-hour sampling put 10.8% of runs beyond z = -2
where the 12-hour sampling put 2.6%.

**An epoch shuffle destroys autocorrelation, and a brightness series has
plenty.**  Two series that are each smooth in time will correlate more than
two sequences of their own values in random order, whether or not they have
anything to do with each other -- and the finer the sampling, the smoother
each series is, so the discrepancy grows with cadence for free.  A tail that
grows on BOTH sides when the cadence doubles is the signature of exactly
that.  So the epoch shuffle cannot say whether any of that tail is real.

WHAT A CORRECT NULL HAS TO DO.  Keep each series' own temporal structure and
destroy only the RELATIONSHIP between the two.  Three ways to do it, with
different assumptions, all provided -- because one choice of null is a
choice, and three that agree are an answer:

* :func:`circular_shift` -- slide one series against the other.  Each series
  is kept intact, so its autocorrelation is preserved EXACTLY rather than
  approximately.  The strongest guarantee and the weakest resolution: a
  series of n epochs has only n - 1 distinct shifts, so its p-value cannot
  go below 1/n however extreme the data are.
* :func:`block_shuffle` -- permute contiguous blocks of length L.  Preserves
  autocorrelation out to lag L and destroys it beyond; L is measured from
  each series rather than assumed (:func:`decorrelation_length`).
* :func:`ft_surrogate` -- randomise the Fourier phases, keeping the amplitude
  spectrum.  Preserves the FULL autocorrelation function by construction
  (Wiener-Khinchin), at the cost of Gaussianising the amplitude distribution,
  which the rank statistic then mostly undoes.

NONE OF THEM SELECTS ANYTHING.  This module scores; it has no threshold, no
cut and no rule, and the probe that calls it registers nothing.
"""

from __future__ import annotations

import numpy as np

__all__ = ["rankdata", "rank_corr_many", "lag1_autocorr",
           "decorrelation_length", "epoch_shuffle", "circular_shift",
           "block_shuffle", "ft_surrogate", "tail_pvalue", "SURROGATES"]


def rankdata(x: np.ndarray) -> np.ndarray:
    """Average ranks along the last axis, ties included.

    Local rather than ``scipy.stats.rankdata`` because this is called on
    (n_surrogate, n_epoch) matrices and the per-row Python overhead of the
    scipy call dominates at 500 surrogates a run.  ``tests`` pin it against
    scipy on tied and untied input, so the saving never becomes a difference.
    """
    x = np.asarray(x, dtype=float)
    one_d = x.ndim == 1
    if one_d:
        x = x[None, :]
    n = x.shape[-1]
    order = np.argsort(x, axis=-1, kind="stable")
    ranks = np.empty(x.shape, dtype=float)
    np.put_along_axis(ranks, order,
                      np.broadcast_to(np.arange(1.0, n + 1.0), x.shape), -1)
    # average the ranks of tied runs
    s = np.take_along_axis(x, order, -1)
    out = ranks.copy()
    for i in range(x.shape[0]):
        row = s[i]
        j = 0
        while j < n:
            k = j
            while k + 1 < n and row[k + 1] == row[j]:
                k += 1
            if k > j:
                avg = 0.5 * (j + k) + 1.0
                idx = order[i, j:k + 1]
                out[i, idx] = avg
            j = k + 1
    return out[0] if one_d else out


def rank_corr_many(ra: np.ndarray, rb: np.ndarray) -> np.ndarray:
    """Spearman of each row of ``ra`` against ``rb``, both already ranks.

    Spearman IS Pearson on ranks, so once the ranks exist this is one
    standardised dot product.  The observed statistic goes through this same
    function as the surrogates do -- scoring the data with one estimator and
    the null with another is how a null stops being a null.
    """
    a = np.atleast_2d(np.asarray(ra, dtype=float))
    b = np.asarray(rb, dtype=float)
    a = a - a.mean(axis=1, keepdims=True)
    b = b - b.mean()
    na = np.sqrt((a * a).sum(axis=1))
    nb = np.sqrt((b * b).sum())
    out = np.full(a.shape[0], np.nan)
    ok = (na > 0) & (nb > 0)
    out[ok] = (a[ok] @ b) / (na[ok] * nb)
    return out


def lag1_autocorr(y: np.ndarray) -> float:
    """Lag-1 autocorrelation on a REGULAR grid, NaN gaps skipped.

    On the grid, not on the compressed series: a gap compressed away turns a
    24-hour step into a 12-hour one and reports structure the data do not
    have.  Pairs that straddle a gap are dropped instead.
    """
    y = np.asarray(y, dtype=float)
    a, b = y[:-1], y[1:]
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 3:
        return float("nan")
    a, b = a[ok], b[ok]
    if np.ptp(a) == 0 or np.ptp(b) == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def decorrelation_length(y: np.ndarray, max_lag: int | None = None) -> int:
    """First lag whose autocorrelation falls below 1/e, in grid steps.

    Measured per series, never assumed: the whole point of this module is
    that the temporal structure is a property of the data, and a block length
    picked by hand would put that property back in by hand.  Floors at 2 --
    a block of 1 is the epoch shuffle again.
    """
    y = np.asarray(y, dtype=float)
    n = y.size
    hi = max_lag if max_lag is not None else max(2, n // 3)
    thr = float(np.exp(-1.0))
    for lag in range(1, hi + 1):
        a, b = y[:-lag], y[lag:]
        ok = np.isfinite(a) & np.isfinite(b)
        if ok.sum() < 3 or np.ptp(a[ok]) == 0 or np.ptp(b[ok]) == 0:
            continue
        if abs(float(np.corrcoef(a[ok], b[ok])[0, 1])) < thr:
            return max(2, lag)
    return max(2, min(hi, n // 2))


# --------------------------------------------------------------- the nulls
def epoch_shuffle(y: np.ndarray, n: int, rng) -> np.ndarray:
    """The PUBLISHED null: a free permutation.  Kept, for comparison."""
    y = np.asarray(y, dtype=float)
    out = np.empty((n, y.size))
    for i in range(n):
        out[i] = rng.permutation(y)
    return out


def circular_shift(y: np.ndarray, n: int, rng) -> np.ndarray:
    """Slide the series, wrapping.  Autocorrelation preserved EXACTLY.

    **Exhaustive, not sampled, and that is the whole point.**  Only
    ``len(y) - 1`` distinct shifts exist.  Drawing 499 of them WITH
    replacement adds no information but makes the empirical p-value look as
    if it had 499 degrees of freedom: a run whose observed rho beats all 8
    distinct shifts of a 9-epoch series would be scored p = 0.002, when the
    evidence is 1 in 9.  The first version of this function did exactly that
    and the calibration table caught it -- it returned p < 0.05 for 10.9% of
    runs where a correct null returns 5%, anti-conservative, in the
    interesting direction.

    So when more surrogates are asked for than exist, every distinct shift is
    returned and no more.  The p-value is then the exact permutation p for
    this null, honestly floored at ``1 / len(y)``, and a 9-epoch run simply
    cannot reach p < 0.1 here however extreme it looks.  That is a real limit
    of short series, reported rather than papered over.
    """
    y = np.asarray(y, dtype=float)
    m = y.size
    if m < 3:
        return np.tile(y, (n, 1))
    if n >= m - 1:
        k = np.arange(1, m)                       # EXHAUSTIVE
    else:
        k = rng.choice(np.arange(1, m), size=n, replace=False)
    idx = (np.arange(m)[None, :] + k[:, None]) % m
    return y[idx]


def block_shuffle(y: np.ndarray, n: int, rng, block: int = 2) -> np.ndarray:
    """Permute contiguous blocks of length ``block``.

    Autocorrelation survives inside a block and is broken across one, so this
    sits between the epoch shuffle (block 1) and the circular shift (block n)
    and makes the dependence on that choice visible.
    """
    y = np.asarray(y, dtype=float)
    m = y.size
    b = int(max(1, min(block, m)))
    starts = np.arange(0, m, b)
    out = np.empty((n, m))
    for i in range(n):
        order = rng.permutation(starts.size)
        buf = np.concatenate([y[starts[j]:starts[j] + b] for j in order])
        out[i] = buf[:m]
    return out


def ft_surrogate(y: np.ndarray, n: int, rng) -> np.ndarray:
    """Phase-randomised surrogates: the amplitude spectrum is preserved.

    Preserving the amplitude spectrum preserves the autocorrelation function
    exactly (Wiener-Khinchin), which is the strongest form of "same temporal
    structure, no relationship".  It Gaussianises the amplitude distribution;
    scoring in ranks afterwards removes most of that, and the three nulls are
    reported together so the assumption is visible rather than load-bearing.

    NaN gaps are filled by linear interpolation for the transform only --
    an FFT has no way to skip a hole.  The fill is reported by the caller as
    a coverage fraction, and a series too gappy to fill is refused upstream.
    """
    y = np.asarray(y, dtype=float)
    m = y.size
    ok = np.isfinite(y)
    if ok.sum() < 4:
        return np.tile(y, (n, 1))
    yy = y.copy()
    if not ok.all():
        idx = np.arange(m)
        yy[~ok] = np.interp(idx[~ok], idx[ok], y[ok])
    f = np.fft.rfft(yy - yy.mean())
    amp = np.abs(f)
    out = np.empty((n, m))
    for i in range(n):
        ph = rng.uniform(0.0, 2.0 * np.pi, size=amp.size)
        ph[0] = 0.0
        if m % 2 == 0:
            ph[-1] = 0.0
        out[i] = np.fft.irfft(amp * np.exp(1j * ph), n=m) + yy.mean()
    out[:, ~ok] = np.nan
    return out


#: name -> generator.  ``epoch`` first, because every table here is read
#: against it: it is the null the published number used.
SURROGATES = {"epoch": epoch_shuffle, "circular": circular_shift,
              "block": block_shuffle, "ft": ft_surrogate}


def tail_pvalue(obs: float, null: np.ndarray, side: str = "left") -> float:
    """The empirical p-value of ``obs`` in ``null``, with the +1 correction.

    An EMPIRICAL p-value, not a z.  A z assumes the null is Gaussian, and a
    rank correlation from nine epochs is not -- which is how defect D30
    happened: a floor that fitted the wrong distribution, quietly, in the
    reassuring direction.  Under a correct null these p-values are uniform,
    so the fraction below 0.05 IS the diagnostic and needs no distributional
    assumption at all.
    """
    null = np.asarray(null, dtype=float)
    null = null[np.isfinite(null)]
    if not np.isfinite(obs) or null.size == 0:
        return float("nan")
    if side == "left":
        c = int(np.sum(null <= obs))
    elif side == "right":
        c = int(np.sum(null >= obs))
    else:
        c = int(np.sum(np.abs(null) >= abs(obs)))
    return float((1 + c) / (1 + null.size))
