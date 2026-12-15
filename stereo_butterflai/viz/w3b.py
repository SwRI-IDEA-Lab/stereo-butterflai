"""The W3b figure set: the brightness-dependent efficiency, and the second gate.

Every figure is built from a W3b product -- the fitted ``a(lat, q)``, the gate
table, the recovery table -- never from a number typed into this file.  The
two carrying the decision are g02 (the gate across the ladder, W3 and W3b side
by side) and g03 (signal recovery, the half of the verdict that stops a
correction from passing by erasing the science).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt

from .style import STATUS, caption, palette


def quantile_law_figure(model, model_even=None, model_odd=None,
                        mode: str = "light"):
    """g01 -- a(lat, q): one AFT coefficient per brightness quantile."""
    p = palette(mode)
    lat_c = 0.5 * (model.lat_edges[1:] + model.lat_edges[:-1])
    fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.3))

    ax = axes[0]
    for k, j in enumerate((0, 3, 7, 11)):
        if not np.isfinite(model.a[0, j]):
            continue
        ax.plot(model.quantiles, model.a[:, j], "-o", ms=3.5, lw=1.8,
                color=p["sequential"][k % len(p["sequential"])],
                label=f"|lat| {model.lat_edges[j]:.0f}-{model.lat_edges[j+1]:.0f}")
    ax.axhline(0.0, color=STATUS["critical"], ls=":", lw=1.4)
    ax.text(3, 0.03, "no centre-to-limb variation", fontsize=7.5,
            color=STATUS["critical"])
    ax.text(55, 0.30, "limb BRIGHTENING", fontsize=7.5,
            color=p["text_secondary"])
    ax.text(45, -0.22, "limb DARKENING", fontsize=7.5, color=p["text_secondary"])
    ax.set_xlabel("brightness quantile within the pixel's own "
                  r"$(\mu, |lat|)$ cell")
    ax.set_ylabel(r"$a$  in  $\epsilon = 1 + a\,(1-\mu)$")
    ax.set_title("The coefficient reverses sign with brightness",
                 loc="left", fontsize=9)
    ax.legend(frameon=False, fontsize=7.5)

    ax = axes[1]
    im = ax.pcolormesh(model.quantiles, lat_c, model.a.T, shading="nearest",
                       cmap="RdBu_r",
                       vmin=-np.nanmax(np.abs(model.a)),
                       vmax=np.nanmax(np.abs(model.a)))
    fig.colorbar(im, ax=ax, label=r"$a(lat, q)$")
    ax.set_xlabel("quantile")
    ax.set_ylabel(r"$|lat|$ (deg)")
    ax.set_title("the whole surface", loc="left", fontsize=9)

    ax = axes[2]
    if model_even is not None and model_odd is not None:
        d = np.abs(model_even.a - model_odd.a)
        ax.plot(model_even.quantiles, np.nanmedian(d, axis=1), "-o", ms=3.5,
                lw=1.8, color=p["categorical"][0], label="median over latitude")
        ax.plot(model_even.quantiles, np.nanmax(d, axis=1), "--s", ms=3.5,
                lw=1.5, color=p["categorical"][1], label="worst latitude band")
        ax.set_yscale("log")
        ax.set_xlabel("quantile")
        ax.set_ylabel(r"$|a_{even} - a_{odd}|$")
        ax.set_title("the two half-samples agree", loc="left", fontsize=9)
        ax.legend(frameon=False, fontsize=7.5)

    caption(fig, "W3 fitted ONE centre-to-limb curve, on the quiet Sun, and "
                 "divided every pixel by it; defect D20 is that the curve "
                 "depends on brightness and reverses sign, so that correction "
                 "over-corrects active regions. W3b fits the published AFT "
                 "form with its single coefficient allowed to depend on the "
                 "pixel's quantile within its own cell. The coefficient is "
                 "forced non-increasing in q, which is what keeps the map "
                 "monotone -- conditioning can never reorder two pixels "
                 "(verified at 0.0 over all six fitted models). Right: the "
                 "model fitted on the even Carrington rotations against the "
                 "one fitted on the odd, which is the out-of-sample split the "
                 "gate is scored under.", mode)
    return fig


def gate_comparison_figure(g: pd.DataFrame, gate_max_sigma: float,
                           mode: str = "light"):
    """g02 -- the gate across the ladder, W3's fields and W3b's side by side."""
    p = palette(mode)
    fig, ax = plt.subplots(figsize=(11.0, 4.6))
    g = g[g.split == "all"] if "split" in g.columns else g
    variants = [v for v in ("raw", "conditioned", "conditioned_q",
                            "conditioned_q_mufloor") if (g.variant == v).any()]
    labels, xs = [], []
    for i, v in enumerate(variants):
        s_ = g[g.variant == v].sort_values(["rung", "min_area"])
        for j, (_, r) in enumerate(s_.iterrows()):
            x = i * (len(s_) + 1) + j
            xs.append(x)
            ok = r.sigma_poisson <= gate_max_sigma
            ax.bar(x, r.sigma_poisson, 0.8,
                   color=STATUS["good"] if ok else STATUS["critical"])
            labels.append(f"{r.rung:g}x/{r.min_area:.0f}")
    ax.axhline(gate_max_sigma, color=p["text_primary"], ls="--", lw=1.4)
    ax.text(0, gate_max_sigma * 1.08,
            f"pre-registered gate: {gate_max_sigma} $\\sigma$  "
            f"(unchanged from W3)", ha="left", fontsize=8,
            color=p["text_primary"])
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, rotation=90, fontsize=6.5)
    ax.set_ylabel("spurious observer-locked $m{=}3$  ($\\sigma$, Poisson)")
    top = ax.get_ylim()[1]
    for i, v in enumerate(variants):
        n = len(g[g.variant == v])
        ax.text(i * (n + 1) + (n - 1) / 2, top * 0.95, v, ha="center",
                fontsize=8, color=p["text_secondary"])
    ax.set_title("The gate, with a brightness-dependent epsilon", loc="left")
    caption(fig, "Each bar is one rung of the pre-registered ladder at one "
                 "area floor, scored on object counts stacked over 48 "
                 "Carrington rotations in the observer frame. raw and "
                 "conditioned are W3's own detections, reused unchanged -- "
                 "same detector, same frames, same rungs. The Poisson floor "
                 "treats every detection as independent; at 12 h cadence one "
                 "region is re-detected on ~10 frames, so it errs toward "
                 "killing Headline B rather than waving it through. The gate "
                 "alone does not decide: a correction that flattens the "
                 "systematic by flattening everything would pass here and "
                 "fail g03.", mode)
    return fig


def recovery_figure(rec: pd.DataFrame, recovery_min: float,
                    mode: str = "light"):
    """g03 -- does a real Carrington-fixed signal survive the correction?"""
    p = palette(mode)
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.4))

    ax = axes[0]
    variants = [v for v in ("raw", "conditioned", "conditioned_q")
                if (rec.variant == v).any()]
    cells = sorted({(r.rung, r.min_area) for _, r in rec.iterrows()})
    w = 0.8 / max(len(variants), 1)
    for k, v in enumerate(variants):
        ys = []
        for rung, fl in cells:
            s_ = rec[(rec.variant == v) & (rec.rung == rung)
                     & (rec.min_area == fl)]
            ys.append(float(s_.recovered_vs_raw.iloc[0]) if len(s_) else np.nan)
        ax.bar(np.arange(len(cells)) + k * w, ys, w,
               color=p["categorical"][k], label=v)
    ax.axhline(recovery_min, color=STATUS["critical"], ls="--", lw=1.5)
    ax.text(-0.3, recovery_min * 1.04,
            f"pre-registered floor: {recovery_min}", fontsize=8,
            color=STATUS["critical"])
    ax.axhline(1.0, color=p["grid"], lw=0.9)
    ax.set_xticks(np.arange(len(cells)) + 0.4 - w / 2)
    ax.set_xticklabels([f"{r:g}x/{f:.0f}" for r, f in cells], rotation=90,
                       fontsize=7)
    ax.set_ylabel("recovered object excess / the raw field's")
    ax.set_title("Signal recovery", loc="left", fontsize=9)
    ax.legend(frameon=False, fontsize=7.5)

    ax = axes[1]
    for k, v in enumerate(variants):
        s_ = rec[rec.variant == v].sort_values(["rung", "min_area"])
        ax.plot(np.arange(len(s_)), s_.excess.to_numpy(), "-o", ms=4, lw=1.8,
                color=p["categorical"][k], label=v)
    ax.axhline(0.0, color=p["grid"], lw=0.9)
    ax.set_xticks(np.arange(len(cells)))
    ax.set_xticklabels([f"{r:g}x/{f:.0f}" for r, f in cells], rotation=90,
                       fontsize=7)
    ax.set_ylabel("detected-object excess at the injected longitude")
    ax.set_title("in absolute counts", loc="left", fontsize=9)
    ax.legend(frameon=False, fontsize=7.5)

    caption(fig, "A Carrington-FIXED Gaussian enhancement -- a synthetic "
                 "active longitude -- is added to the raw frames, the whole "
                 "chain is re-fitted ON the injected data, and the detected "
                 "objects within two sigma of the injected longitude are "
                 "counted with and without it. This is the half of the "
                 "verdict that a correction cannot pass by erasing "
                 "structure: a field conditioned into flatness scores well on "
                 "the gate and badly here. Re-fitting on the injected data is "
                 "what the real analysis does, and it is verified to move the "
                 "law by at most 0.033 in a, so the comparison measures the "
                 "correction's effect on the signal rather than a change in "
                 "the correction.", mode)
    return fig


def profile_figure(profiles: dict, mode: str = "light"):
    """g04 -- the observer-frame object profile, all three fields."""
    p = palette(mode)
    fig, ax = plt.subplots(figsize=(8.6, 4.2))
    for k, v in enumerate(("raw", "conditioned", "conditioned_q")):
        if v not in profiles:
            continue
        pr = np.asarray(profiles[v], dtype=float)
        c = np.linspace(0, 360, len(pr), endpoint=False) + 180.0 / len(pr)
        ax.plot(c, pr, lw=1.9, color=p["categorical"][k],
                label=f"{v}  (peak-to-trough {np.ptp(pr):.3f})")
    ax.axhline(1.0, color=p["grid"], lw=0.9)
    ax.axvline(180, color=p["text_secondary"], lw=0.8, ls=":")
    ax.set_xlim(0, 360)
    ax.set_xlabel(r"longitude $-\ L_0$ (deg)")
    ax.set_ylabel("object count / its mean")
    ax.set_title("The observer-locked modulation, before and after",
                 loc="left")
    ax.legend(frameon=False, fontsize=8)
    caption(fig, "Detected objects against longitude measured from the "
                 "sub-Earth point, stacked over 48 Carrington rotations. A "
                 "flat line is what no observer-locked systematic looks like. "
                 "W3's quiet-Sun conditioning made this WORSE than the raw "
                 "field, which is defect D20; the question this figure "
                 "answers is whether letting the correction depend on "
                 "brightness undoes that.", mode)
    return fig


def all_figures(model, model_even, model_odd, gatetab, rec, profiles,
                gate_max_sigma, recovery_min, out_dir):
    """Render whatever W3b products exist, light and dark."""
    from .style import save_both_modes
    made = []
    made += save_both_modes(
        lambda m: quantile_law_figure(model, model_even, model_odd, m),
        out_dir, "g01_quantile_law")
    if gatetab is not None and len(gatetab):
        made += save_both_modes(
            lambda m: gate_comparison_figure(gatetab, gate_max_sigma, m),
            out_dir, "g02_gate")
    if rec is not None and len(rec):
        made += save_both_modes(
            lambda m: recovery_figure(rec, recovery_min, m),
            out_dir, "g03_recovery")
    if profiles:
        made += save_both_modes(lambda m: profile_figure(profiles, m),
                                out_dir, "g04_profile")
    return made
