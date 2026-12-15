"""W3b: the brightness-dependent efficiency, eps(mu, lat, q).

WHY THIS EXISTS.  W3 fitted eps on the p10 quiet-Sun tracer and divided every
pixel by it.  That is only correct if one centre-to-limb law describes all
brightness levels, and defect D20 is the measurement that it does not: the
limb/centre ratio falls monotonically with brightness percentile and REVERSES
SIGN, from 1.496 at p10 to 0.881 at p99 over |lat| < 15, and 1.291 to 0.603
over |lat| < 50.  The quiet Sun brightens toward the limb; the active-region
cores that drive detection do not.  Conditioning on the quiet-Sun law
therefore divided limb-viewed active regions down by a factor they never
obeyed and DEEPENED the observer-locked deficit it was meant to remove.

THE MODEL (pre-registered, preregistered.second_attempt.model):

    eps(mu, lat, q) = 1 + a(lat, q) * (1 - mu)

the published AFT form with its single coefficient allowed to depend on the
pixel's quantile ``q`` within its own (mu, lat) population.  Three properties
are deliberate and each is enforced here:

* ``a`` MAY BE NEGATIVE.  The bright tail limb-darkens, so the non-negativity
  that W3's NNLS fit relied on -- justified by "limb brightening is monotone"
  -- is exactly wrong for high q.  Monotonicity in mu is instead guaranteed by
  the form itself, which is linear.
* ``a`` IS FORCED NON-INCREASING IN q, by :func:`enforce_monotone_in_q`.  If a
  brighter pixel were corrected by a LARGER ``a`` than a dimmer one at the same
  mu, the map could reorder the two, and a correction that changes which pixel
  is brighter is not a correction.  With ``a`` non-increasing the map is
  strictly increasing in brightness; :func:`check_monotone` verifies it
  numerically rather than trusting the argument.
* ``eps == 1 at mu == 1`` for EVERY q, so ``preregistered.eps_unit_at_mu``
  holds unchanged and the threshold ladder transfers exactly as before.  Note
  the conditioned band median is still not 1.0 (defect D17): rungs are measured
  from the field's own per-frame level, here as everywhere.

WHAT THIS MODEL IS NOT, AND WHY.  The natural brightness-dependent correction
is full quantile mapping -- map every pixel to the value at its own quantile in
the disk-centre distribution.  That would force the pixel distribution to be
identical at every mu, which makes the threshold-crossing rate mu-independent
BY CONSTRUCTION and would pass the gate while measuring nothing.  This model
has one free coefficient per (lat band, quantile knot) and cannot do that;
``config._validate`` refuses ``model != 'aft_per_quantile'`` for the same
reason.  Whether the restraint was enough is not argued here, it is tested:
the pre-registered verdict is the gate AND the recovery of an injected
Carrington-fixed signal.

Knots are flat-extended below the lowest populated mu bin, the same rule as
``preregistered.clv_extrapolation``, and those pixels are flagged.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .. import grid
from ..io import fits_map

__all__ = ["QuantileEfficiency", "frame_knots", "stack_knots", "fit_a",
           "enforce_monotone_in_q", "check_monotone", "conditioned_frame_q"]


def _cell_index(mu: np.ndarray, mu_edges: np.ndarray, lat_edges: np.ndarray,
                lat: np.ndarray | None = None):
    """``(cell, ok)`` -- flat (mu_bin, lat_bin) index per pixel, -1 outside."""
    lat = grid.working_lat() if lat is None else np.asarray(lat, dtype=float)
    nmu, nlat = len(mu_edges) - 1, len(lat_edges) - 1
    alat = np.abs(lat)[:, None] * np.ones((1, mu.shape[1]))
    mi = np.digitize(mu, mu_edges) - 1
    li = np.digitize(alat, lat_edges) - 1
    # np.digitize puts a value exactly ON the top edge in the bin ABOVE the
    # last, so mu == 1.0 -- a pixel at exact disk centre, and |lat| == 60.0 --
    # would be dropped.  Both edges are closed here, the same closed-top rule
    # the working grid uses (docs/conventions.md section 1).
    mi = np.where(mu == mu_edges[-1], nmu - 1, mi)
    li = np.where(alat == lat_edges[-1], nlat - 1, li)
    ok = np.isfinite(mu) & (mi >= 0) & (mi < nmu) & (li >= 0) & (li < nlat)
    return np.where(ok, mi * nlat + li, -1), ok


def _by_cell(cell: np.ndarray, ok: np.ndarray, values: np.ndarray, ncell: int):
    """Pixels sorted by cell, with the slice boundaries -- one pass, no loop."""
    sel = ok & np.isfinite(values)
    idx = np.flatnonzero(sel.ravel())
    key = cell.ravel()[idx]
    val = values.ravel()[idx]
    order = np.argsort(key, kind="stable")
    key, val, idx = key[order], val[order], idx[order]
    bounds = np.searchsorted(key, np.arange(ncell + 1))
    return idx, val, bounds


def frame_knots(frame: np.ndarray, mu: np.ndarray, quiet_sun: float, *,
                quantiles: np.ndarray, mu_edges: np.ndarray,
                lat_edges: np.ndarray, min_pixels: int = 500,
                floor: float | None = None,
                lat: np.ndarray | None = None) -> dict[str, np.ndarray]:
    """One frame's brightness quantiles per (mu, |lat|) cell.

    Returns ``cell`` (flat index), ``n_pixels`` and ``q{...}`` arrays of
    ``I / quiet_sun``.  No-data is NaN **or** sub-floor, via ``_mask_low``
    (hard rule 10); normalising by the frame's own quiet Sun first is what
    removes hazard H2's secular drift before any shape in mu is looked at.
    """
    if quiet_sun is None or not np.isfinite(quiet_sun) or quiet_sun <= 0:
        raise ValueError(f"quiet_sun must be finite and positive, got {quiet_sun!r}")
    quantiles = np.asarray(quantiles, dtype=float)
    vals = fits_map._mask_low(np.asarray(frame, dtype="float64"), floor) / float(quiet_sun)
    ncell = (len(mu_edges) - 1) * (len(lat_edges) - 1)
    cell, ok = _cell_index(mu, mu_edges, lat_edges, lat)
    _, val, bounds = _by_cell(cell, ok, vals, ncell)

    cells, npix, knots = [], [], []
    for c in range(ncell):
        s, e = bounds[c], bounds[c + 1]
        if e - s < min_pixels:
            continue
        cells.append(c)
        npix.append(e - s)
        knots.append(np.percentile(val[s:e], quantiles))
    out = {"cell": np.asarray(cells, dtype=np.int32),
           "n_pixels": np.asarray(npix, dtype=np.int64)}
    k = np.asarray(knots, dtype=float).reshape(len(cells), len(quantiles))
    for j, q in enumerate(quantiles):
        out[f"q{q:g}"] = k[:, j]
    return out


def stack_knots(shards, quantiles: np.ndarray, ncell: int
                ) -> tuple[np.ndarray, np.ndarray]:
    """``(T[nq, ncell], n_frames[ncell])`` -- the median knot across frames.

    The MEDIAN across frames, not the mean: one frame in which a huge active
    region happens to sit in a cell should move the stack by one vote, exactly
    as in the W3 tracer stack (clv.stack_frames).
    """
    quantiles = np.asarray(quantiles, dtype=float)
    acc = [[[] for _ in range(ncell)] for _ in quantiles]
    for d in shards:
        cells = np.asarray(d["cell"])
        for j, q in enumerate(quantiles):
            col = np.asarray(d[f"q{q:g}"], dtype=float)
            for c, v in zip(cells, col):
                if np.isfinite(v):
                    acc[j][int(c)].append(float(v))
    T = np.full((len(quantiles), ncell), np.nan)
    n = np.zeros(ncell, dtype=int)
    for c in range(ncell):
        if acc[0][c]:
            n[c] = len(acc[0][c])
            for j in range(len(quantiles)):
                T[j, c] = float(np.median(acc[j][c]))
    return T, n


def fit_a(T: np.ndarray, n_frames: np.ndarray, *, mu_edges: np.ndarray,
          lat_edges: np.ndarray, min_mu_bins: int = 6) -> np.ndarray:
    """``a[nq, nlat]`` -- the AFT coefficient per quantile and latitude band.

    Each band is normalised at the LARGEST mu it actually sees, never
    extrapolated up to mu = 1: at |lat| 57.5 the largest observed mu is ~0.66,
    and normalising there is what the W3 fit got wrong before NNLS was imposed.
    """
    nmu, nlat = len(mu_edges) - 1, len(lat_edges) - 1
    nq = T.shape[0]
    muc = 0.5 * (mu_edges[1:] + mu_edges[:-1])
    Tg = T.reshape(nq, nmu, nlat)
    ng = n_frames.reshape(nmu, nlat)
    a = np.full((nq, nlat), np.nan)
    for j in range(nlat):
        okmu = ng[:, j] > 0
        if okmu.sum() < min_mu_bins:
            continue
        mm = muc[okmu]
        x = 1.0 - mm
        ref = int(np.argmax(mm))
        for k in range(nq):
            y = Tg[k, okmu, j]
            if not np.all(np.isfinite(y)) or y[ref] <= 0:
                continue
            y = y / y[ref]
            a[k, j] = float(np.sum((y - 1.0) * x) / np.sum(x * x))
    return a


def enforce_monotone_in_q(a: np.ndarray) -> tuple[np.ndarray, float]:
    """Force ``a`` non-increasing in q.  Returns ``(a, total_movement)``.

    See the module docstring: a brighter pixel must not be corrected by a
    larger coefficient than a dimmer one at the same mu, or the map could
    reorder them.  The measured ``a`` is already nearly monotone, so this is a
    guard rather than a transform -- the movement is reported so that is
    checkable rather than asserted.
    """
    filled = np.where(np.isfinite(a), a, np.inf)
    out = np.minimum.accumulate(filled, axis=0)
    out = np.where(np.isfinite(a), out, np.nan)
    moved = float(np.nansum(np.abs(np.where(np.isfinite(a), out - a, 0.0))))
    return out, moved


@dataclass(frozen=True)
class QuantileEfficiency:
    """eps(mu, lat, q), its knots, and the provenance of both."""

    quantiles: np.ndarray
    mu_edges: np.ndarray
    lat_edges: np.ndarray
    knots: np.ndarray          # (nq, ncell) brightness at each quantile
    a: np.ndarray              # (nq, nlat) the AFT coefficient
    n_frames: np.ndarray       # (ncell,)
    monotone_movement: float = 0.0
    split: str = "all"

    @property
    def nlat(self) -> int:
        return len(self.lat_edges) - 1

    @property
    def nmu(self) -> int:
        return len(self.mu_edges) - 1

    def filled_knots(self) -> tuple[np.ndarray, np.ndarray]:
        """Knots with empty low-mu cells flat-extended, and the filled mask.

        The same rule as ``preregistered.clv_extrapolation``: below the lowest
        populated mu bin the law is HELD FLAT, never extrapolated, and the
        pixels so conditioned are flagged.
        """
        nq, nmu, nlat = len(self.quantiles), self.nmu, self.nlat
        T = self.knots.reshape(nq, nmu, nlat).copy()
        n = self.n_frames.reshape(nmu, nlat)
        filled = np.zeros((nmu, nlat), dtype=bool)
        for j in range(nlat):
            pop = np.flatnonzero(n[:, j] > 0)
            if pop.size == 0:
                continue
            lo = pop.min()
            for i in range(lo):
                T[:, i, j] = T[:, lo, j]
                filled[i, j] = True
        return T.reshape(nq, nmu * nlat), filled

    def to_frame(self) -> pd.DataFrame:
        nq, nlat = len(self.quantiles), self.nlat
        rows = {"quantile": np.repeat(self.quantiles, nlat),
                "lat_bin": np.tile(np.arange(nlat), nq),
                "a": self.a.reshape(-1)}
        return pd.DataFrame(rows)

    def write(self, path: Path) -> Path:
        np.savez_compressed(
            path, quantiles=self.quantiles, mu_edges=self.mu_edges,
            lat_edges=self.lat_edges, knots=self.knots, a=self.a,
            n_frames=self.n_frames,
            monotone_movement=np.array(self.monotone_movement),
            split=np.array(self.split))
        return path

    @classmethod
    def read(cls, path: Path) -> "QuantileEfficiency":
        z = np.load(path, allow_pickle=False)
        return cls(quantiles=z["quantiles"], mu_edges=z["mu_edges"],
                   lat_edges=z["lat_edges"], knots=z["knots"], a=z["a"],
                   n_frames=z["n_frames"],
                   monotone_movement=float(z["monotone_movement"]),
                   split=str(z["split"]))

    def check_monotone(self, n: int = 400) -> float:
        """Largest violation of "brighter in => brighter out", over all cells.

        Zero means the map never reorders two pixels.  Returned rather than
        asserted so a pipeline can record it.
        """
        T, _ = self.filled_knots()
        worst = 0.0
        muc = 0.5 * (self.mu_edges[1:] + self.mu_edges[:-1])
        for c in range(T.shape[1]):
            kn = T[:, c]
            j = c % self.nlat
            aj = self.a[:, j]
            good = np.isfinite(kn) & np.isfinite(aj)
            if good.sum() < 3:
                continue
            mu = muc[c // self.nlat]
            v = np.linspace(kn[good][0], kn[good][-1], n)
            q = np.interp(v, kn[good], self.quantiles[good])
            a = np.interp(q, self.quantiles[good], aj[good])
            out = v / (1.0 + a * (1.0 - mu))
            d = np.diff(out)
            if d.size and d.min() < 0:
                worst = max(worst, float(-d.min()))
        return worst


def check_monotone(model: QuantileEfficiency, n: int = 400) -> float:
    return model.check_monotone(n)


def conditioned_frame_q(frame: np.ndarray, mu: np.ndarray, quiet_sun: float,
                        model: QuantileEfficiency, *,
                        floor: float | None = None,
                        lat: np.ndarray | None = None,
                        ) -> tuple[np.ndarray, np.ndarray]:
    """``(contrast, eps_extrapolated)`` under the brightness-dependent model.

    Each pixel's quantile is read off its own (mu, |lat|) cell's measured
    knots, its coefficient interpolated in q, and the AFT form applied.  A
    pixel outside the knot range takes the end coefficient -- held flat, never
    extrapolated, the same convention as everywhere else in W3.
    """
    lat = grid.working_lat() if lat is None else np.asarray(lat, dtype=float)
    if quiet_sun is None or not np.isfinite(quiet_sun) or quiet_sun <= 0:
        raise ValueError(f"quiet_sun must be finite and positive, got {quiet_sun!r}")
    if frame.shape != mu.shape:
        raise ValueError(f"frame shape {frame.shape} != mu shape {mu.shape}")

    vals = fits_map._mask_low(np.asarray(frame, dtype="float64"), floor) / float(quiet_sun)
    T, filled = model.filled_knots()
    ncell = T.shape[1]
    cell, ok = _cell_index(mu, model.mu_edges, model.lat_edges, lat)
    idx, val, bounds = _by_cell(cell, ok, vals, ncell)

    out = np.full(vals.size, np.nan)
    extrap = np.zeros(vals.size, dtype=bool)
    muf = mu.ravel()
    fill_flat = filled.reshape(-1)
    for c in range(ncell):
        s, e = bounds[c], bounds[c + 1]
        if s == e:
            continue
        kn = T[:, c]
        j = c % model.nlat
        aj = model.a[:, j]
        good = np.isfinite(kn) & np.isfinite(aj)
        if good.sum() < 3:
            continue
        q = np.interp(val[s:e], kn[good], model.quantiles[good])
        a = np.interp(q, model.quantiles[good], aj[good])
        eps = 1.0 + a * (1.0 - muf[idx[s:e]])
        with np.errstate(invalid="ignore", divide="ignore"):
            out[idx[s:e]] = np.where(eps > 0, val[s:e] / eps, np.nan)
        extrap[idx[s:e]] = fill_flat[c]
    out = out.reshape(vals.shape)
    extrap = extrap.reshape(vals.shape) & np.isfinite(out)
    return out.astype("float32"), extrap
