"""Figures for the splitting-signal diagnostic: s01-s07.

Every panel is built from a probe product and nothing is typed in.  Three
carry something the prose cannot.

``s01`` puts the signal distribution and its MATCHED control on one axis, so
a reader cannot see the signal without seeing what it has to beat -- and it
shows the separation distributions underneath, because the two barely
overlap and the matched n is what that costs.  ``s04`` shows the shuffle null
beside the measured aperture correlation in the same units.  ``s06`` plots
the temperature sequence as a sequence, against formation temperature on a
log axis, with the gate's verdict written on the panel: a channel comparison
read without the gate is a measurement of a palette.

Nothing here draws a threshold.  The probe selects nothing, and a dashed line
across a histogram is how a diagnostic turns into a rule by accident.
"""

from __future__ import annotations

import numpy as np
from matplotlib import pyplot as plt

from .style import STATUS, caption, palette

__all__ = ["depth_control_figure", "topology_figure", "kinematic_figure",
           "temporal_figure", "shuffle_figure", "channel_figure",
           "gate_figure", "cadence_figure", "null_figure",
           "agreement_figure", "all_figures"]

_NOT_A_RULE = ("This is a DIAGNOSTIC. It selects nothing, and no splitting "
               "rule may be adopted from it without a prior "
               "pre-registration (hard rule 8, PI decision D4).")


def _finite(x):
    x = np.asarray(x, dtype=float)
    return x[np.isfinite(x)]


# --------------------------------------------------------------------- s01
def depth_control_figure(sp, ct, *, mode="light", col_name="depth_aperture_pct"):
    """s01 -- the signal, its control, and the separation overlap beneath."""
    p = palette(mode)
    c = p["categorical"]
    fig, axes = plt.subplots(2, 1, figsize=(8.4, 6.4),
                             gridspec_kw={"height_ratios": [2.0, 1.0]})
    de = ct[ct.control == "different_envelope"]
    ri = ct[ct.control == "random_interior"]

    ax = axes[0]
    bins = np.linspace(0, 60, 61)
    for data, lab, colour in ((_finite(sp[col_name]),
                               "co-envelope pairs (SIGNAL)", c[0]),
                              (_finite(de[col_name]),
                               "different envelopes (CONTROL 1)", c[1]),
                              (_finite(ri[col_name]),
                               "group vs random interior (CONTROL 2)", c[2])):
        if data.size:
            ax.hist(data, bins=bins, density=True, histtype="step", lw=1.8,
                    color=colour, label=f"{lab}   n = {data.size}")
    ax.set_xlabel("saddle depth, within-frame percentile points")
    ax.set_ylabel("density")
    ax.set_title("how deep is the saddle between two groups?")
    ax.legend(fontsize=7.5, frameon=False)
    ax.grid(alpha=0.25, lw=0.5)

    ax = axes[1]
    for data, lab, colour in ((_finite(sp.sep_deg), "co-envelope", c[0]),
                              (_finite(de.sep_deg), "different envelopes",
                               c[1])):
        if data.size:
            ax.hist(data, bins=np.linspace(0, 180, 73), density=True,
                    histtype="step", lw=1.6, color=colour, label=lab)
    ax.set_xlabel("separation between the two groups (deg)")
    ax.set_ylabel("density")
    ax.set_title("and how far apart are they?  the overlap is the matched n")
    ax.legend(fontsize=7.5, frameon=False)
    ax.grid(alpha=0.25, lw=0.5)

    caption(fig, "A co-envelope pair is inside one footprint and a "
                 "different-envelope pair is not, so their separations sit "
                 "in different places and matching on separation throws most "
                 "of both away. Read the top panel only with the bottom one. "
                 + _NOT_A_RULE, mode)
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------- s02
def topology_figure(summ, *, mode="light"):
    """s02 -- every Arm A statistic as an AUC against each control."""
    p = palette(mode)
    c = p["categorical"]
    d = summ[np.isfinite(summ.auc_signal_shallower)]
    if not len(d):
        fig, ax = plt.subplots(figsize=(8.0, 3.0))
        ax.text(0.5, 0.5, "no matched control rows", ha="center",
                va="center")
        return fig
    tags = sorted(d.set_tag.unique())
    fig, axes = plt.subplots(1, len(tags), figsize=(5.6 * len(tags), 4.6),
                             squeeze=False)
    controls = ["different_envelope", "random_interior", "rotated_longitude"]
    for ax, tag in zip(axes[0], tags):
        g = d[(d.set_tag == tag)
              & (d.matching.isin(("pooled", "by_construction")))]
        stats = [s for s in g.statistic.unique() if s != "(none reportable)"]
        y = np.arange(len(stats))
        for k, ctrl in enumerate(controls):
            gg = g[g.control == ctrl].set_index("statistic")
            vals = [gg.auc_signal_shallower.get(s, np.nan) for s in stats]
            ax.scatter(vals, y + (k - 1) * 0.22, s=34, color=c[k],
                       label=ctrl.replace("_", " "), zorder=3)
        ax.axvline(0.5, color=p["text_secondary"], lw=1.0, ls=":")
        ax.annotate("0.5 = no information", xy=(0.5, 0.02),
                    xycoords=("data", "axes fraction"), fontsize=7,
                    color=p["text_secondary"], ha="center")
        ax.set_yticks(y)
        ax.set_yticklabels(stats, fontsize=7.5)
        ax.set_ylim(-0.8, len(stats) - 0.2)
        ax.set_xlim(-0.02, 1.02)
        ax.set_xlabel("AUC: P(co-envelope pair is SHALLOWER)")
        ax.set_title(tag, fontsize=8.5)
        ax.grid(alpha=0.25, lw=0.5, axis="x")
        ax.legend(fontsize=7, frameon=False, loc="lower right")
    caption(fig, "Each point is a measured separation between co-envelope "
                 "pairs and one control, never a cut. Values far from 0.5 in "
                 "EITHER direction carry information; which direction says "
                 "what the statistic means. " + _NOT_A_RULE, mode)
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------- s03
def kinematic_figure(kin, *, mode="light", min_epochs=4):
    """s03 -- Arm C: the separation rate against its own scatter."""
    p = palette(mode)
    c = p["categorical"]
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.2))
    g = kin[kin.n_epochs >= min_epochs]

    ax = axes[0]
    for k, (tag, gg) in enumerate(g.groupby("set_tag")):
        v = _finite(gg.kmas_sep_rate)
        if v.size:
            ax.hist(v, bins=np.linspace(-2, 2, 49), density=True,
                    histtype="step", lw=1.7, color=c[k],
                    label=f"{tag}  n = {v.size}")
    ax.axvline(0.0, color=p["text_secondary"], lw=1.0, ls=":")
    ax.set_xlabel("separation rate between the two groups (deg/day)")
    ax.set_ylabel("density")
    ax.set_title("do two groups in one envelope separate?")
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.25, lw=0.5)

    ax = axes[1]
    x = _finite(g.kmas_sep_rate_sd)
    y = np.abs(g.kmas_sep_rate.to_numpy(dtype=float))
    ok = np.isfinite(y) & np.isfinite(g.kmas_sep_rate_sd.to_numpy(float))
    ax.scatter(g.kmas_sep_rate_sd.to_numpy(float)[ok], y[ok], s=12,
               color=c[0], alpha=0.55, edgecolor="none")
    lim = max(0.1, float(np.nanpercentile(np.r_[x, y[ok]], 98)))
    ax.plot([0, lim], [0, lim], color=STATUS["critical"], lw=1.4,
            label="rate = its own scatter")
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_xlabel("straight-line residual scatter (deg/day)")
    ax.set_ylabel("|separation rate| (deg/day)")
    ax.set_title("and is the rate bigger than the noise on it?")
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.25, lw=0.5)

    caption(fig, "There is no external control for a kinematic rate, and "
                 "none is invented: what it has to beat is its own residual "
                 "scatter. Points below the line carry no information "
                 "however long the run. " + _NOT_A_RULE, mode)
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------- s04
def shuffle_figure(tmp, *, mode="light", min_epochs=6):
    """s04 -- Arm B's aperture correlation against CONTROL 3, the shuffle."""
    p = palette(mode)
    c = p["categorical"]
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.2))
    g = tmp[(tmp.n_epochs_present >= min_epochs) & tmp.window_complete]

    ax = axes[0]
    bins = np.linspace(-1, 1, 41)
    for data, lab, colour in (
            (_finite(g.raw_rho), "raw", c[3]),
            (_finite(g.mures_rho), "mu-regressed (SIGNAL)", c[0]),
            (_finite(g.shuffle_rho_mean), "epoch-shuffled (CONTROL 3)",
             c[1])):
        if data.size:
            ax.hist(data, bins=bins, density=True, histtype="step", lw=1.7,
                    color=colour, label=f"{lab}  n = {data.size}")
    ax.axvline(0.0, color=p["text_secondary"], lw=1.0, ls=":")
    ax.set_xlabel("Spearman correlation of the two apertures")
    ax.set_ylabel("density")
    ax.set_title("do the two apertures vary together?")
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.25, lw=0.5)

    ax = axes[1]
    v = _finite(g.shuffle_z)
    if v.size:
        ax.hist(v, bins=np.linspace(-5, 5, 51), color=c[0], alpha=0.85)
    for s, lab in ((-2.0, None), (2.0, "+/- 2 sigma")):
        ax.axvline(s, color=STATUS["warning"], lw=1.2, ls="--", label=lab)
    ax.set_xlabel("signal against its own shuffle null (sigma)")
    ax.set_ylabel("runs")
    ax.set_title("and is that more than chance ordering?")
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.25, lw=0.5)

    caption(fig, "The shuffle preserves each aperture's intensity "
                 "distribution exactly and breaks only the ORDERING -- the "
                 "null that replaced a misapplied Poisson floor in W6 "
                 "(defect D30). A two-aperture common-mode residual "
                 "correlation is -1 by construction and is not shown. "
                 + _NOT_A_RULE, mode)
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------- s05
def temporal_figure(tmp, *, mode="light", min_epochs=6):
    """s05 -- growth asynchrony, transients, and the mu check."""
    p = palette(mode)
    c = p["categorical"]
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0))
    g = tmp[(tmp.n_epochs_present >= min_epochs) & tmp.window_complete]

    ax = axes[0]
    for k, (col, lab) in enumerate((("lag_peak_days", "time of peak"),
                                    ("lag_half_days", "time of half rise"))):
        v = _finite(g[col])
        if v.size:
            ax.hist(v, bins=np.linspace(-8, 8, 33), density=True,
                    histtype="step", lw=1.7, color=c[k],
                    label=f"{lab}  n = {v.size}")
    ax.axvline(0.0, color=p["text_secondary"], lw=1.0, ls=":")
    ax.set_xlabel("lag, aperture a minus aperture b (days)")
    ax.set_ylabel("density")
    ax.set_title("do the two rise at different times?")
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.25, lw=0.5)

    ax = axes[1]
    v = np.r_[_finite(g.transient_frac_a), _finite(g.transient_frac_b)]
    if v.size:
        ax.hist(v, bins=np.linspace(0, 0.5, 26), color=c[2], alpha=0.85)
    ax.set_xlabel("fraction of epochs that are single-frame excursions")
    ax.set_ylabel("apertures")
    ax.set_title("flares and eruptions: measured, not assumed")
    ax.grid(alpha=0.25, lw=0.5)

    ax = axes[2]
    v = np.r_[_finite(g.mu_corr_a), _finite(g.mu_corr_b)]
    if v.size:
        ax.hist(v, bins=np.linspace(-1, 1, 41), color=c[1], alpha=0.85)
    ax.axvline(0.0, color=p["text_secondary"], lw=1.0, ls=":")
    ax.set_xlabel("Spearman(aperture level, emission angle)")
    ax.set_ylabel("apertures")
    ax.set_title("THE MU TRAP: how much of a rise is geometry?")
    ax.grid(alpha=0.25, lw=0.5)

    caption(fig, "Intensity growth is partly a region rotating toward disc "
                 "centre. The conditioned field removes the MEAN "
                 "centre-to-limb curve only, and defect D20 says that curve "
                 "is brightness-dependent -- weakest exactly over active "
                 "region cores -- so the right panel travels with the left "
                 "two. " + _NOT_A_RULE, mode)
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------- s06
def gate_figure(gate, verdict=None, *, mode="light"):
    """s06 -- the 304 PNG against the 304 FITS, which gates Arm D."""
    p = palette(mode)
    c = p["categorical"]
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.4))

    ax = axes[0]
    ax.scatter(gate.fits_bottleneck_pct, gate.png_bottleneck_pct, s=16,
               color=c[0], alpha=0.6, edgecolor="none")
    # Limits from the data, not 0-100.  A full-range axis would compress
    # every point into a corner and make the agreement look better than the
    # correlation says it is.
    v = np.r_[_finite(gate.fits_bottleneck_pct),
              _finite(gate.png_bottleneck_pct)]
    lo, hi = (float(v.min()) - 2, float(v.max()) + 2) if v.size else (0, 100)
    ax.plot([lo, hi], [lo, hi], color=p["text_secondary"], lw=1.0, ls=":")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("saddle percentile, 304 FITS (12-hourly, JPL)")
    ax.set_ylabel("saddle percentile, 304 PNG (6-hourly, NRL)")
    ax.set_title("the same pairs, down two independent paths")
    ax.grid(alpha=0.25, lw=0.5)

    ax = axes[1]
    ax.scatter(gate.fits_depth_pct, gate.png_depth_pct, s=16, color=c[1],
               alpha=0.6, edgecolor="none")
    lim = 1.05 * float(np.nanmax(np.r_[gate.fits_depth_pct.to_numpy(float),
                                       gate.png_depth_pct.to_numpy(float)]))
    ax.plot([0, lim], [0, lim], color=p["text_secondary"], lw=1.0, ls=":")
    ax.set_xlabel("depth percentile, FITS")
    ax.set_ylabel("depth percentile, PNG")
    ax.set_title("and the depth, reported but not gated")
    ax.grid(alpha=0.25, lw=0.5)

    if verdict:
        ok = verdict.get("passes")
        txt = (f"GATE {'PASS' if ok else 'FAIL'}:  "
               f"rho = {verdict.get('rho', float('nan')):.3f} "
               f"(>= {verdict.get('min_rho')}),  "
               f"core order agrees "
               f"{verdict.get('order_agree', float('nan')):.3f} "
               f"(>= {verdict.get('min_order_agree')}),  n = "
               f"{verdict.get('n')}")
        fig.text(0.5, 0.995, txt, ha="center", va="top", fontsize=8.5,
                 color=STATUS["good" if ok else "critical"])
    caption(fig, "The 6-hourly PNG and the 12-hourly FITS are DIFFERENT "
                 "composites, so this tests the palette inversion and the "
                 "two products' agreement at once. If it fails, no 195 or "
                 "284 number is quoted at all.", mode)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    return fig


# --------------------------------------------------------------------- s07
def channel_figure(ch, mk, *, mode="light"):
    """s07 -- the temperature sequence, in ranks and only in ranks."""
    p = palette(mode)
    c = p["categorical"]
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.2))
    waves = sorted(ch.wavelength.unique(), key=lambda w: mk[int(w)])

    ax = axes[0]
    for k, w in enumerate(waves):
        v = _finite(ch[ch.wavelength == w].depth_pct)
        if v.size:
            ax.hist(v, bins=np.linspace(0, 60, 41), density=True,
                    histtype="step", lw=1.8, color=c[k],
                    label=f"{w} A  ({mk[int(w)]:.2f} MK)  n = {v.size}")
    ax.set_xlabel("saddle depth, within-frame percentile points")
    ax.set_ylabel("density")
    ax.set_title("does a hotter channel separate what 304 blends?")
    ax.legend(fontsize=7.5, frameon=False)
    ax.grid(alpha=0.25, lw=0.5)

    ax = axes[1]
    xs, ys, lo, hi = [], [], [], []
    for w in waves:
        v = _finite(ch[ch.wavelength == w].depth_pct)
        if not v.size:
            continue
        xs.append(mk[int(w)])
        ys.append(float(np.median(v)))
        lo.append(float(np.percentile(v, 25)))
        hi.append(float(np.percentile(v, 75)))
    if xs:
        ax.errorbar(xs, ys,
                    yerr=[np.array(ys) - np.array(lo),
                          np.array(hi) - np.array(ys)],
                    fmt="o-", color=c[0], capsize=3, lw=1.6, ms=6)
        for x, y, w in zip(xs, ys, waves):
            ax.annotate(f"{w} A", (x, y), textcoords="offset points",
                        xytext=(6, 6), fontsize=8)
    ax.set_xscale("log")
    ax.set_xlabel("nominal formation temperature (MK)")
    ax.set_ylabel("median depth percentile  [IQR]")
    ax.set_title("read as a sequence, not as three points")
    ax.grid(alpha=0.25, lw=0.5)

    caption(fig, "Depth is a WITHIN-FRAME PERCENTILE in every panel. The PNG "
                 "is 8-bit and byte-scaled per frame, so it carries the "
                 "ORDER of intensities and nothing about their spacing, and "
                 "no physical depth is quoted for any channel. 171 A is not "
                 "served by this product, so there is no 1.0 MK rung. "
                 + _NOT_A_RULE, mode)
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------- s08
def cadence_figure(cad, *, mode="light", min_epochs=6):
    """s08 -- Arm B at 12 hours against Arm B at 6 hours, same product.

    The question is whether doubling the cadence reveals asynchrony, so the
    comparison that matters is png6 against png12 -- the SAME series, the
    same compositor, the same estimator, decimated.  png6 against the FITS
    would confound cadence with product and is not drawn as if it answered
    anything.
    """
    p = palette(mode)
    c = p["categorical"]
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.3))

    u = cad[(cad.n_epochs_present >= min_epochs)
            & cad.window_complete.astype(bool)]
    order = ["fits12_contrast", "fits12_pct", "png12", "png6"]
    label = {"fits12_contrast": "FITS 12 h\ncontrast",
             "fits12_pct": "FITS 12 h\npercentile",
             "png12": "PNG 12 h\npercentile",
             "png6": "PNG 6 h\npercentile"}

    ax = axes[0]
    data = [_finite(u[u.sampling == k].shuffle_z) for k in order]
    bp = ax.boxplot(data, whis=(5, 95), showfliers=False, widths=0.6,
                    patch_artist=True, medianprops=dict(color=p["text_primary"]))
    for b, col in zip(bp["boxes"], [c[2], c[2], c[0], c[1]]):
        b.set_facecolor(col)
        b.set_alpha(0.55)
        b.set_edgecolor(p["text_secondary"])
    ax.axhline(0.0, color=p["text_secondary"], lw=1.0, ls=":")
    ax.set_xticklabels([label[k] for k in order], fontsize=7.5)
    ax.set_ylabel("signal against its own epoch-shuffle null (sigma)")
    ax.set_title("the asynchrony statistic does not move")
    ax.grid(alpha=0.25, lw=0.5, axis="y")

    ax = axes[1]
    j = (u[u.sampling == "png6"].merge(u[u.sampling == "png12"],
                                       on="run_key", suffixes=("_6", "_12")))
    ax.scatter(j.shuffle_z_12, j.shuffle_z_6, s=12, color=c[0], alpha=0.5,
               edgecolor="none")
    v = np.r_[_finite(j.shuffle_z_12), _finite(j.shuffle_z_6)]
    lo, hi = (float(np.percentile(v, 1)), float(np.percentile(v, 99))) \
        if v.size else (-3, 3)
    ax.plot([lo, hi], [lo, hi], color=p["text_secondary"], lw=1.0, ls=":")
    for k in (-2.0, 2.0):
        ax.axhline(k, color=p["text_secondary"], lw=0.6, ls="--", alpha=0.6)
        ax.axvline(k, color=p["text_secondary"], lw=0.6, ls="--", alpha=0.6)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("shuffle z at 12 h")
    ax.set_ylabel("shuffle z at 6 h")
    ax.set_title(f"the same {len(j)} runs, both cadences")
    ax.grid(alpha=0.25, lw=0.5)

    ax = axes[2]
    # BOTH tails, because only the asymmetry is evidence: a null compared
    # against a shuffle that destroys all autocorrelation inflates |z| on
    # both sides when the sampling gets finer, and that is not asynchrony.
    labs, neg, pos = [], [], []
    for k in order:
        z = _finite(u[u.sampling == k].shuffle_z)
        labs.append(label[k])
        neg.append(100.0 * float(np.mean(z < -2)) if z.size else np.nan)
        pos.append(100.0 * float(np.mean(z > 2)) if z.size else np.nan)
    x = np.arange(len(order))
    ax.bar(x - 0.19, neg, width=0.36, color=c[3], alpha=0.85,
           label="z < -2  (apertures APART)")
    ax.bar(x + 0.19, pos, width=0.36, color=c[0], alpha=0.85,
           label="z > +2  (apertures TOGETHER)")
    ax.set_xticks(x)
    ax.set_xticklabels(labs, fontsize=7.5)
    ax.set_ylabel("% of runs")
    ax.set_title("both tails grow; the sign does not change")
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.25, lw=0.5, axis="y")

    caption(fig, "Doubling the cadence does not turn the 12-hour null into "
                 "a signal. Finer sampling is more autocorrelated, so a null "
                 "that destroys the ordering inflates |z| on BOTH sides -- "
                 "which is why both tails are drawn. NOT A SPLITTING RULE.",
            mode)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    return fig


# --------------------------------------------------------------------- s09
def null_figure(rates, self_test=None, excess=None, *, mode="light"):
    """s09 -- the epoch shuffle against nulls that keep the autocorrelation.

    Three panels, in the order the argument runs: does each null return its
    own nominal rate on data with no signal; what the real series' rates are
    on each side; and what excess survives the null that can be believed.
    """
    p = palette(mode)
    c = p["categorical"]
    nulls = ["epoch", "circular", "block", "ft"]
    cols = dict(zip(nulls, [c[3], c[2], c[4 % len(c)], c[0]]))
    fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.3))

    ax = axes[0]
    if self_test is not None and len(self_test):
        s = self_test[self_test.n == 20]
        for k in nulls:
            g = s[s.null == k].sort_values("lag1")
            ax.plot(g.lag1, g.reject_rate, marker="o", ms=4, lw=1.4,
                    color=cols[k], label=k)
        ax.axhline(0.05, color=p["text_secondary"], lw=1.0, ls=":")
        ax.text(0.01, 0.052, "nominal 0.05", fontsize=7,
                color=p["text_secondary"])
        for x, lab in ((0.25, "12 h"), (0.54, "6 h")):
            ax.axvspan(x - 0.05, x + 0.05, color=p["text_secondary"],
                       alpha=0.10)
            ax.text(x, ax.get_ylim()[1], lab, fontsize=7, ha="center",
                    va="top", color=p["text_secondary"])
    ax.set_xlabel("lag-1 autocorrelation of each series")
    ax.set_ylabel("rejection rate at a nominal 0.05")
    ax.set_title("on UNRELATED series: does the null work?")
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.25, lw=0.5)

    ax = axes[1]
    order = ["png12", "png6"]
    x = np.arange(len(order) * 2)
    w = 0.2
    for i, k in enumerate(nulls):
        vals = []
        for samp in order:
            for side in ("left", "right"):
                r = rates[(rates.sampling == samp) & (rates.null == k)
                          & (rates.side == side)]
                vals.append(float(r["frac_p_lt_0.1"].iloc[0])
                            if len(r) else np.nan)
        ax.bar(x + (i - 1.5) * w, vals, width=w, color=cols[k], alpha=0.9,
               label=k)
    ax.axhline(0.10, color=p["text_secondary"], lw=1.0, ls=":")
    ax.set_xticks(x)
    ax.set_xticklabels(["12 h\nAPART", "12 h\ntogether",
                        "6 h\nAPART", "6 h\ntogether"], fontsize=7.5)
    ax.set_ylabel("fraction of runs with p < 0.1")
    ax.set_title("the real series, both tails")
    ax.legend(fontsize=7, frameon=False, ncol=2)
    ax.grid(alpha=0.25, lw=0.5, axis="y")

    ax = axes[2]
    if excess is not None and len(excess):
        lab, val, col = [], [], []
        for samp in order:
            for side in ("left", "right"):
                r = excess[(excess.sampling == samp) & (excess.side == side)]
                if not len(r):
                    continue
                lab.append(f"{'12 h' if samp == 'png12' else '6 h'}\n"
                           f"{'APART' if side == 'left' else 'together'}")
                val.append(float(r.excess_points.iloc[0]))
                col.append(c[3] if side == "left" else c[0])
        ax.bar(np.arange(len(val)), val, color=col, alpha=0.9, width=0.62)
        ax.set_xticks(np.arange(len(lab)))
        ax.set_xticklabels(lab, fontsize=7.5)
    ax.axhline(0.0, color=p["text_secondary"], lw=1.0)
    ax.set_ylabel("excess over the null's own rate (points)")
    ax.set_title("what survives the believable null")
    ax.grid(alpha=0.25, lw=0.5, axis="y")

    caption(fig, "The epoch shuffle invents signal on autocorrelated series "
                 "and 6-hourly series are twice as autocorrelated as "
                 "12-hourly ones, so the 6-hour negative tail was mostly the "
                 "null. What survives is an excess of pairs moving TOGETHER. "
                 "NOT A SPLITTING RULE.", mode)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    return fig


# --------------------------------------------------------------------- s10
def agreement_figure(tab, miss=None, *, mode="light"):
    """s10 -- recall against blending, and what the misses are made of.

    The left panel is the trade-off the PI's question comes down to: every
    cell of both ladders, recall up against the fraction of recovered
    sunspot groups that had to share their EUV object.  Contours of
    `one_to_one` = recall * (1 - blending) are drawn so the reader can see
    the shape of that surface WITHOUT the figure naming a winner -- it is a
    near-side, observer-locked quantity and choosing a cell by it is what
    PI decision D4 forbids.  No point is starred and no cell is labelled
    'best'.
    """
    p = palette(mode)
    col = p["categorical"]
    n = 2 if miss is None else 3
    fig, axes = plt.subplots(1, n, figsize=(5.3 * n, 4.2))

    ax = axes[0]
    xs = np.linspace(0.0, 0.62, 160)
    for lev in (0.3, 0.4, 0.5, 0.6, 0.7, 0.8):
        ys = lev / (1 - xs)
        ok = ys <= 1.0                       # recall is a fraction: clip, do
        if not ok.any():                     # not let the contour run off
            continue
        ax.plot(xs[ok], ys[ok], lw=0.7, ls=":", color=p["grid"], zorder=1)
        ax.text(xs[ok][-1], ys[ok][-1], f" {lev:.1f}", fontsize=6,
                color=p["text_secondary"], va="bottom", ha="right")
    for i, (det, g) in enumerate(tab.groupby("detector")):
        g = g.sort_values(["rung", "min_area_deg2"])
        for floor, gg in g.groupby("min_area_deg2"):
            gg = gg.sort_values("rung")
            ax.plot(gg.blending, gg.recall, "-o", color=col[i], lw=1.2,
                    ms=5 if floor == 15.0 else 4,
                    mfc=col[i] if floor == 15.0 else p["surface"],
                    label=f"{det}, {floor:.0f} deg2", zorder=3)
        for r in g.itertuples(index=False):
            ax.annotate(f"{r.rung:.1f}", (r.blending, r.recall),
                        textcoords="offset points", xytext=(5, -2),
                        fontsize=6, color=p["text_secondary"])
    ax.set_ylim(0.40, 1.03)
    ax.set_xlim(0.05, 0.63)
    ax.set_xlabel("blending: recovered groups sharing an EUV object")
    ax.set_ylabel("near-side KMAS recall")
    ax.set_title("the trade-off, both ladders")
    ax.legend(fontsize=6.5, frameon=False, loc="lower right")
    ax.grid(alpha=0.25, lw=0.5)

    ax = axes[1]
    t2 = tab.sort_values("one_to_one")
    lab = [f"{r.detector[:4]} {r.rung:.1f}x/{r.min_area_deg2:.0f}"
           for r in t2.itertuples(index=False)]
    y = np.arange(len(t2))
    ax.barh(y, t2.recall, 0.62, color=col[0], label="recall")
    ax.barh(y, t2.one_to_one, 0.62, color=STATUS["warning"],
            label="and not shared (1:1)")
    ax.set_yticks(y)
    ax.set_yticklabels(lab, fontsize=6.5)
    ax.set_xlabel("fraction of near-side sunspot group-days")
    ax.set_title("DESCRIPTIVE -- NOT AN OBJECTIVE FUNCTION")
    ax.legend(fontsize=6.5, frameon=False, loc="lower right")
    ax.grid(alpha=0.25, lw=0.5, axis="x")

    if miss is not None and len(miss):
        ax = axes[2]
        ct = [[int(((~miss.above_threshold) & (~miss.any_looser)).sum()),
               int(((~miss.above_threshold) & (miss.any_looser)).sum())],
              [int(((miss.above_threshold) & (~miss.any_looser)).sum()),
               int(((miss.above_threshold) & (miss.any_looser)).sum())]]
        ct = np.asarray(ct, dtype=float)
        im = ax.imshow(ct, cmap="YlOrBr", aspect="auto")
        for i in range(2):
            for j in range(2):
                ax.text(j, i, f"{int(ct[i, j])}\n{ct[i, j] / ct.sum():.1%}",
                        ha="center", va="center", fontsize=9,
                        color="black" if ct[i, j] < ct.max() * 0.6 else "white")
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["no looser cell\nreaches it",
                            "some looser cell\ndoes"], fontsize=7)
        ax.set_yticks([0, 1])
        ax.set_yticklabels(["below the rung\n(FAINT)",
                            "above the rung\n(SMALL)"], fontsize=7)
        ax.set_title("the misses at the product cell")
        fig.colorbar(im, ax=ax, fraction=0.046, label="group-days")

    caption(fig, "Where the sunspot record and the EUV catalogue disagree. "
                 "Loosening buys recall and costs blending along every arm "
                 "of both ladders; the adaptive detector buys the reverse. "
                 "The dotted contours are recall x (1 - blending): a shape, "
                 "not a target. KMAS is NEAR-SIDE ONLY and the near side "
                 "rotates at hazard H1's period, so no cell may be CHOSEN "
                 "by any quantity here (hard rule 8, PI decision D4).", mode)
    return fig


def all_figures(out_dir, *, sp=None, ct=None, summ=None, kin=None, tmp=None,
                gate=None, verdict=None, ch=None, mk=None, cad=None, rates=None,
                self_test=None, excess=None, agree=None,
                miss=None):
    """Render whatever the probe has produced, light and dark."""
    from .style import save_both_modes
    made = []
    if sp is not None and ct is not None and len(sp) and len(ct):
        made += save_both_modes(lambda m: depth_control_figure(sp, ct,
                                                               mode=m),
                                out_dir, "s01_depth_vs_control")
    if summ is not None and len(summ):
        made += save_both_modes(lambda m: topology_figure(summ, mode=m),
                                out_dir, "s02_arm_a_auc")
    if kin is not None and len(kin):
        made += save_both_modes(lambda m: kinematic_figure(kin, mode=m),
                                out_dir, "s03_arm_c_kinematic")
    if tmp is not None and len(tmp):
        made += save_both_modes(lambda m: shuffle_figure(tmp, mode=m),
                                out_dir, "s04_arm_b_shuffle")
        made += save_both_modes(lambda m: temporal_figure(tmp, mode=m),
                                out_dir, "s05_arm_b_growth")
    if gate is not None and len(gate):
        made += save_both_modes(lambda m: gate_figure(gate, verdict, mode=m),
                                out_dir, "s06_png_fits_gate")
    if ch is not None and len(ch) and mk:
        made += save_both_modes(lambda m: channel_figure(ch, mk, mode=m),
                                out_dir, "s07_temperature_sequence")
    if cad is not None and len(cad):
        made += save_both_modes(lambda m: cadence_figure(cad, mode=m),
                                out_dir, "s08_cadence")
    if rates is not None and len(rates):
        made += save_both_modes(
            lambda m: null_figure(rates, self_test, excess, mode=m),
            out_dir, "s09_autocorrelation_nulls")
    if agree is not None and len(agree):
        made += save_both_modes(
            lambda m: agreement_figure(agree, miss, mode=m),
            out_dir, "s10_kmas_agreement")
    return made
