"""The efficiency field epsilon(mu, lat): fit, evaluate, serialise.

epsilon is the measured 304 A centre-to-limb curve, normalised so that

    epsilon(mu = 1, lat) == 1      (preregistered.eps_unit_at_mu)

which is the whole reason the pre-registered threshold ladder transfers
VERBATIM onto the conditioned contrast.  Normalising anywhere else would
quietly re-register thresholds that were fixed in W0 and hashed ever since.

MODEL.  epsilon is a polynomial in ``(1 - mu)`` with no constant term beyond 1:

    epsilon(mu, lat) = 1 + sum_k a_k(lat) (1 - mu)^k

``'aft'`` is the one-term case, which is exactly the form of the only published
304 number -- ``I(mu) = I_c [1 + 0.36 (1 - mu)]`` from the AFT pipeline -- so
``a_1`` is directly comparable to 0.36 and the comparison needs no translation.
``'poly3'`` is the fallback if one term leaves structured residuals.

THE FIT IS NEVER EXTRAPOLATED (preregistered.clv_extrapolation = 'flat').
Below the fit-domain edge -- the lowest mu at which the stack is well enough
sampled, empirically mu ~ 0.3 -- epsilon is HELD FLAT at its edge value and the
pixel is flagged.  The reason is measured, not stylistic: the worst-viewed
longitude sits at mu ~ 0.012 in 2011Q1 and mu ~ 0.126 in 2014Q3, because the
three observers are only near-equilateral in mid-2012.  A curve fitted mostly
above mu = 0.3 and evaluated at mu = 0.01 is extrapolation across a factor of
1.7, applied hardest exactly where the data are thinnest.

Latitude enters by INTERPOLATION between band centres, not as a step: a step in
epsilon would print latitude-band edges into every conditioned map and then
into every detected object's boundary.

A SINGLE SHARED CURVE IS APPLIED, per the PI decision in planning.  Per-observer
curves are fitted and reported -- they are this product's inter-instrument
transform, which defect D5 says the compositor never computed -- but they are
NOT applied, because a fitted per-observer multiplicative offset is itself an
observer-locked m = 3 term, which is hazard H1's exact morphology.  Correcting
with it would risk manufacturing or erasing the very thing the W3 gate tests.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Sequence

import numpy as np

__all__ = ["EfficiencyModel", "fit_efficiency", "fit_per_observer", "aft_a",
           "slope_at_disk_centre"]

_ORDERS = {"aft": 1, "poly2": 2, "poly3": 3}


@dataclass(frozen=True)
class EfficiencyModel:
    """epsilon(mu, lat), with its fit domain and its provenance."""

    model: str
    lat_centres: np.ndarray          # (nlat,) degrees, |lat|
    coeffs: np.ndarray               # (nlat, order) coefficients of (1-mu)^k, k>=1
    mu_fit_lo: np.ndarray            # (nlat,) fit-domain lower edge
    scale: np.ndarray                # (nlat,) tracer value at mu = 1 (not applied)
    n_cells: np.ndarray              # (nlat,) cells the band was fitted on
    rms: np.ndarray                  # (nlat,) fractional residual rms

    @property
    def order(self) -> int:
        return self.coeffs.shape[1]

    def _interp(self, arr: np.ndarray, alat: np.ndarray) -> np.ndarray:
        """Interpolate a per-band quantity to |lat|, flat outside the bands."""
        return np.interp(alat, self.lat_centres, arr,
                         left=arr[0], right=arr[-1])

    def evaluate(self, mu: np.ndarray, lat: np.ndarray,
                 ) -> tuple[np.ndarray, np.ndarray]:
        """``(epsilon, extrapolated)`` at ``mu`` and ``lat``, broadcast together.

        ``extrapolated`` is True where mu fell below the fit-domain edge and
        epsilon was held flat -- the flag W9 needs to weight or exclude those
        pixels.  epsilon is NaN where mu is NaN: "unobserved" and "seen
        edge-on" are different statements (defect D15).
        """
        mu = np.asarray(mu, dtype="float64")
        alat = np.abs(np.asarray(lat, dtype="float64"))
        mu, alat = np.broadcast_arrays(mu, alat)

        lo = self._interp(self.mu_fit_lo, alat)
        below = np.isfinite(mu) & (mu < lo)
        mu_eff = np.where(below, lo, mu)

        x = 1.0 - mu_eff
        eps = np.ones_like(x)
        for k in range(self.order):
            eps = eps + self._interp(self.coeffs[:, k], alat) * x ** (k + 1)
        eps = np.where(np.isfinite(mu), eps, np.nan)
        return eps, below

    # ------------------------------------------------------------ storage
    def to_frame(self):
        import pandas as pd
        rows = []
        for i, lc in enumerate(self.lat_centres):
            row: dict[str, Any] = {
                "model": self.model, "lat_centre": float(lc),
                "mu_fit_lo": float(self.mu_fit_lo[i]),
                "scale": float(self.scale[i]), "n_cells": int(self.n_cells[i]),
                "rms": float(self.rms[i]),
            }
            for k in range(self.order):
                row[f"a{k + 1}"] = float(self.coeffs[i, k])
            rows.append(row)
        return pd.DataFrame(rows)

    @classmethod
    def from_frame(cls, df) -> "EfficiencyModel":
        df = df.sort_values("lat_centre").reset_index(drop=True)
        model = str(df["model"].iloc[0])
        order = _ORDERS[model]
        return cls(
            model=model,
            lat_centres=df["lat_centre"].to_numpy(float),
            coeffs=np.column_stack([df[f"a{k + 1}"].to_numpy(float)
                                    for k in range(order)]),
            mu_fit_lo=df["mu_fit_lo"].to_numpy(float),
            scale=df["scale"].to_numpy(float),
            n_cells=df["n_cells"].to_numpy(int),
            rms=df["rms"].to_numpy(float),
        )

    @classmethod
    def read(cls, path: str | Path) -> "EfficiencyModel":
        import pandas as pd
        return cls.from_frame(pd.read_parquet(path))


def aft_a(model: EfficiencyModel, lat: float = 0.0) -> float:
    """The AFT coefficient ``a`` at a latitude, for comparison with 0.36.

    Only defined for a model fitted IN THE AFT FORM, ``eps = 1 + a (1 - mu)``.
    For any higher-order model the first coefficient is the slope at DISK
    CENTRE, which is a different quantity and is not comparable to the
    published number -- on this product it reads 0.317 at the equator against
    a true AFT-form 0.683, and 0.000 polewards of |lat| 40 for bands whose
    limb brightening is real and large.  A number that wrong while still
    looking plausible is worse than a crash, so this raises instead of
    returning it; use :func:`slope_at_disk_centre` when that is what is
    wanted.
    """
    if model.model != "aft":
        raise ValueError(
            f"aft_a is only meaningful for an AFT-form fit, not "
            f"model={model.model!r}: its first coefficient is the slope at "
            f"disk centre, not the published AFT coefficient. Fit with "
            f"model='aft' for the comparison, or call slope_at_disk_centre().")
    return float(np.interp(abs(lat), model.lat_centres, model.coeffs[:, 0]))


def slope_at_disk_centre(model: EfficiencyModel, lat: float = 0.0) -> float:
    """``d eps / d(1 - mu)`` at ``mu = 1``: the model's first coefficient.

    This is NOT the AFT coefficient for any model but ``aft`` -- see
    :func:`aft_a`.
    """
    return float(np.interp(abs(lat), model.lat_centres, model.coeffs[:, 0]))


def _fit_band(x: np.ndarray, y: np.ndarray, w: np.ndarray, order: int
              ) -> tuple[np.ndarray, float, float]:
    """Least squares ``y = c (1 + sum a_k x^k)`` with ``c, a_k >= 0``.

    ``x`` is ``1 - mu``, so every basis function is non-negative and a
    non-negative coefficient set makes epsilon MONOTONE in mu and bounded
    below by 1.  That is not a cosmetic constraint; it is the one that makes
    the model usable at all, for a measured reason.

    A pixel at ``|lat| = 57.5`` is never seen at ``mu = 1``: the observers sit
    near the equator, so that band's largest observed ``mu`` is about 0.66.
    Normalising epsilon to 1 at ``mu = 1`` therefore EXTRAPOLATES the fit over
    0.34 in mu for the poleward bands -- the same sin this module forbids at
    the limb-ward end.  An unconstrained cubic extrapolated that far came back
    non-monotone in 8 of 12 latitude bands and dipped to epsilon = 0.874,
    i.e. it invented a darkening near disk centre out of an extrapolation.
    Constraining the coefficients removes the freedom to do that, and 304 A
    limb BRIGHTENING is monotone in the first place.

    Solved as a non-negative least squares problem, so the constraint is
    enforced exactly rather than by penalty.
    """
    from scipy.optimize import nnls

    design = np.column_stack([np.ones_like(x)] + [x ** (k + 1) for k in range(order)])
    sw = np.sqrt(w)
    beta, _ = nnls(design * sw[:, None], y * sw)
    c = float(beta[0])
    if not np.isfinite(c) or c <= 0:
        raise ValueError("centre-to-limb fit returned a non-positive disk-centre value")
    resid = y - design @ beta
    frac_rms = float(np.sqrt(np.average(resid ** 2, weights=w)) / c)
    return beta[1:] / c, c, frac_rms


def fit_efficiency(stack, *, model: str = "aft", tracer: str = "p10",
                   lat_centres: Sequence[float] | None = None,
                   mu_centres: Sequence[float] | None = None,
                   min_frames: int = 1, min_pixels: int = 1,
                   observers: Sequence[int] | None = None) -> EfficiencyModel:
    """Fit epsilon on the stacked CLV table, one band of |lat| at a time.

    ``stack`` is the output of :func:`.clv.stack_frames`; it must carry
    ``mu_centre`` and ``lat_centre`` columns (the pipeline attaches them from
    the config bin edges, so the model never re-derives a grid).

    Only cells inside the fit domain are used, and the fit-domain edge is
    recorded per band so :meth:`EfficiencyModel.evaluate` can hold epsilon flat
    below it.  Cells are weighted by pixel count, so a bin scraped together
    from a few hundred pixels cannot outvote one built from a hundred thousand.
    """
    import pandas as pd

    if model not in _ORDERS:
        raise ValueError(f"unknown model {model!r}; known: {sorted(_ORDERS)}")
    order = _ORDERS[model]

    df = pd.DataFrame(stack)
    if observers is not None:
        df = df[df["winner"].isin(list(observers))]
    good = df[(df["n_frames"] >= int(min_frames))
              & (df["n_pixels"] >= int(min_pixels))
              & np.isfinite(df[tracer])]
    if not len(good):
        raise ValueError("no stack cells survive the fit-domain cuts")

    bands = sorted(good["lat_centre"].unique())
    coeffs, lo, scale, ncell, rms = [], [], [], [], []
    for lc in bands:
        b = good[good["lat_centre"] == lc]
        # Pool the observers by averaging each mu bin across them FIRST, so a
        # band where one observer happens to contribute more cells cannot tilt
        # the shared curve toward that observer's offset (D5 / decision D4).
        agg = b.groupby("mu_centre").apply(
            lambda g: pd.Series({
                "y": np.average(g[tracer], weights=g["n_pixels"]),
                "w": g["n_pixels"].sum()}),
            include_groups=False).reset_index()
        if len(agg) <= order:
            raise ValueError(f"latitude band {lc}: only {len(agg)} mu bins, "
                             f"cannot fit order {order}")
        a, c, fr = _fit_band(1.0 - agg["mu_centre"].to_numpy(float),
                             agg["y"].to_numpy(float),
                             agg["w"].to_numpy(float), order)
        coeffs.append(a)
        lo.append(float(agg["mu_centre"].min()))
        scale.append(c)
        ncell.append(int(len(b)))
        rms.append(fr)

    return EfficiencyModel(
        model=model,
        lat_centres=np.asarray(bands, dtype=float),
        coeffs=np.asarray(coeffs, dtype=float).reshape(len(bands), order),
        mu_fit_lo=np.asarray(lo, dtype=float),
        scale=np.asarray(scale, dtype=float),
        n_cells=np.asarray(ncell, dtype=int),
        rms=np.asarray(rms, dtype=float),
    )


def fit_per_observer(stack, **kw: Any) -> dict[str, EfficiencyModel]:
    """One model per observer -- MEASURED AND REPORTED, NEVER APPLIED.

    These three curves are this product's inter-instrument transform, the thing
    defect D5 records the compositor as never having computed ("EUVI-A is never
    normalised against EUVI-B at all").  They belong in the W3 report with
    uncertainties.  They are deliberately not used to condition the cube; see
    this module's docstring.
    """
    from ..geometry.emission import CODE_OBSERVER, OBSERVER_CODE
    out = {}
    for name, code in OBSERVER_CODE.items():
        try:
            out[name] = fit_efficiency(stack, observers=[code], **kw)
        except ValueError:
            continue
    assert set(out) <= set(CODE_OBSERVER.values())
    return out
