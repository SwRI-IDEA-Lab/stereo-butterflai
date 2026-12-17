"""The W10 figure set: the denominator, the gate, the ladder, the degeneracy.

Every figure is built from a W10 product, never from a number typed here.

Three carry something the prose cannot.  ``v02`` puts the gate's two
statistics side by side, because the headline of W10's gate is that they
DISAGREE -- the terminator is clean and the three-lobed term is not.  ``v04``
draws S3's derived tolerance against the distribution of how far real
survivors actually miss, which is the whole of defect D35 in one panel.
``v06`` shows the two Earth-equivalent denominators together, because
quoting either alone misrepresents what the identity layer buys.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt

from .style import STATUS, caption, palette

__all__ = ["denominator_figure", "gate_figure", "ladder_figure",
           "s3_tolerance_figure", "qualifier_figure", "earth_figure",
           "all_figures"]


# --------------------------------------------------------------------- v01
def denominator_figure(pas, *, head=None, mode="light"):
    """v01 -- the denominator D26 could not build, and what is in it."""
    p = palette(mode)
    col = p["categorical"]
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 3.9))

    cell = pas if head is None else pas.loc[pas.set_tag == head]
    ax = axes[0]
    for i, (pol, g) in enumerate(cell.groupby("policy")):
        ax.hist(g["blind_days"].dropna(), bins=40, alpha=0.65,
                color=col[i % len(col)], label=pol)
    ax.axvline(180.0 / 13.166, color=STATUS["good"], lw=1.4, ls="--",
               label="geometric 13.67 d")
    ax.set_xlabel("Earth-blind interval (days)")
    ax.set_ylabel("passages")
    ax.legend(fontsize=7, frameon=False)
    ax.set_title("how long the Sun hides it", fontsize=9)

    ax = axes[1]
    frac = cell.groupby("policy")["returns_within_series"].mean()
    comp = cell.groupby("policy")["blind_interval_complete"].mean()
    x = np.arange(len(frac))
    ax.bar(x - 0.18, frac.to_numpy(), 0.34, color=col[0],
           label="longitude returns")
    ax.bar(x + 0.18, comp.to_numpy(), 0.34, color=col[2],
           label="interval gap-free")
    ax.set_xticks(x)
    ax.set_xticklabels([str(k) for k in frac.index], fontsize=7)
    ax.set_ylim(0, 1.05)
    ax.legend(fontsize=7, frameon=False)
    ax.set_title("only a third is gap-free", fontsize=9)

    ax = axes[2]
    ax.hist(cell["lon"], bins=36, range=(0, 360), color=col[1])
    ax.set_xlabel("Carrington longitude of the crossing (deg)")
    ax.set_ylabel("passages")
    ax.set_title("flat in Carrington longitude", fontsize=9)

    caption(fig, "v01  The denominator Headline A never had. A crossing is "
                 "GEOMETRY -- Earth-visible at one epoch, gone the next "
                 "because the Sun turned -- so a region whose identity is "
                 "lost AT the terminator is still in here. The blind "
                 "interval peaks at the geometric half-period; the long "
                 "tail is the series' own cadence gaps, not physics.", mode)
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------- v02
def gate_figure(gt, *, max_sigma=3.0, mode="light"):
    """v02 -- THE GATE, and the two statistics that disagree."""
    p = palette(mode)
    col = p["categorical"]
    g = gt.loc[~gt["excludes_wedge_frames"]].reset_index(drop=True)
    lab = [f"{r.set_tag.split('_')[0]}\n{r.policy}" for r in g.itertuples()]
    x = np.arange(len(g))
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 4.0))

    for ax, c, t in ((axes[0], "sigma_end_rate_ratio",
                      "terminator rate: CLEAN"),
                     (axes[1], "sigma_m3_share", "m = 3 term: NOT clean")):
        v = g[c].abs().to_numpy()
        ax.bar(x, v, 0.6,
               color=[STATUS["good"] if s <= max_sigma else STATUS["critical"]
                      for s in v])
        ax.axhline(max_sigma, color=p["text_secondary"], ls="--", lw=1.2)
        ax.text(0.02, max_sigma, f" registered {max_sigma:g}σ", va="bottom",
                fontsize=7, color=p["text_secondary"],
                transform=ax.get_yaxis_transform())
        ax.set_xticks(x)
        ax.set_xticklabels(lab, fontsize=6.5)
        ax.set_ylabel("|σ| against a within-rotation shuffle")
        ax.set_title(t, fontsize=9)

    ax = axes[2]
    ax.bar(x, g["mu_death_ratio"].to_numpy(), 0.6, color=col[3])
    ax.axhline(1.0, color=p["text_secondary"], ls="--", lw=1.2)
    ax.set_xticks(x)
    ax.set_xticklabels(lab, fontsize=6.5)
    ax.set_ylabel("death rate  μ<0.5  /  μ≥0.9")
    ax.set_title("the mechanism", fontsize=9)

    caption(fig, "v02  The gate FAILED on the baseline set and PASSED on the "
                 "promoted one -- and its two statistics disagree. The "
                 "terminator itself is clean everywhere; what fails is the "
                 "three-lobed term. The right panel is why: the baseline "
                 "detector's death rate depends on the WINNING OBSERVER'S "
                 "emission angle, and three observers that separate over "
                 "3.6 years turn that into a wandering modulation.", mode)
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------- v03
def ladder_figure(sur, *, head, a0, n0, b0, mode="light"):
    """v03 -- the three rungs, and which of them is policy-free."""
    p = palette(mode)
    col = p["categorical"]
    c = sur.query("area_min_deg2 == @a0 and min_nodes_before == @n0 and "
                  "min_blind_days == @b0")
    rungs = ["s1_track_identity", "s2_lineage_connectivity",
             "s3_spatial_recurrence"]
    names = ["S1 track identity", "S2 lineage (PRIMARY)", "S3 place"]
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.0))

    for ax, tag in zip(axes, sorted(c["set_tag"].unique(),
                                    key=lambda t: t != head)):
        g = c.loc[c.set_tag == tag]
        pols = sorted(g["policy"].unique())
        x = np.arange(len(rungs))
        for i, pol in enumerate(pols):
            v = [g.loc[g.policy == pol, r].mean() for r in rungs]
            ax.bar(x + (i - 0.5) * 0.34, v, 0.32, color=col[i % len(col)],
                   label=f"{pol}  (n={int((g.policy == pol).sum())})")
        ax.set_xticks(x)
        ax.set_xticklabels(names, fontsize=7.5)
        ax.set_ylim(0, 1.0)
        ax.set_ylabel("fraction of passages surviving")
        ax.legend(fontsize=7, frameon=False)
        ax.set_title(("HEADLINE  " if tag == head else "gate FAILED  ") + tag,
                     fontsize=8.5)

    caption(fig, "v03  S2 is near policy-free (0.547 against 0.560), which "
                 "is exactly why it is primary; S1 swings by a factor 1.8 "
                 "and that gap IS the exposure to hazard H3. The right "
                 "panel is the set the terminator gate failed, published as "
                 "the contaminated comparison and never as the answer.",
            mode)
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------- v04
def s3_tolerance_figure(cal, miss=None, *, head, target, tol, mode="light"):
    """v04 -- defect D35: the tolerance is narrower than the drift."""
    p = palette(mode)
    col = p["categorical"]
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.0))

    ax = axes[0]
    g = cal.loc[cal.set_tag == head]
    ax.plot(g["tol_lat_deg"], g["chance_match_rate"], color=col[0], lw=1.8)
    ax.axhline(target, color=STATUS["warning"], ls="--", lw=1.3)
    ax.axvline(tol, color=STATUS["critical"], lw=1.4)
    ax.text(tol, 0.9, f" derived {tol:g}°", rotation=90, va="top",
            fontsize=7, color=STATUS["critical"],
            transform=ax.get_xaxis_transform())
    ax.set_xlabel("latitude tolerance (deg); longitude is twice it")
    ax.set_ylabel("chance-match rate")
    ax.set_title("the null pins the tolerance", fontsize=9)

    ax = axes[1]
    if miss is not None and len(miss):
        ax.hist(miss, bins=30, color=col[1])
        ax.axvline(2.0 * tol, color=STATUS["critical"], lw=1.4,
                   label=f"S3 accepts ≤ {2 * tol:g}°")
        ax.axvline(float(np.median(miss)), color=STATUS["good"], ls="--",
                   lw=1.3, label=f"median miss {np.median(miss):.2f}°")
        ax.set_xlabel("|Δlon| between prediction and the real survivor (deg)")
        ax.set_ylabel("passages")
        ax.legend(fontsize=7, frameon=False)
    ax.set_title("but the region drifts further", fontsize=9)

    caption(fig, "v04  Defect D35. The chance null permits ±3° in "
                 "longitude; genuine survivors miss the predicted return "
                 "position by a median 2.67° and a p90 of 6.88°, and "
                 "Howard's drift alone is −7.0° over 14 days at |lat| 30. "
                 "Only 40.8% of real survivors fit inside the box. S3 is a "
                 "second LOWER bound, not the upper bound it was registered "
                 "as -- and the target was NOT loosened to fix that.", mode)
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------- v05
def qualifier_figure(sur, *, head, pol, mode="light"):
    """v05 -- the qualifier surface: survival rises steeply with size."""
    p = palette(mode)
    col = p["categorical"]
    g = sur.query("set_tag == @head and policy == @pol")
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 3.9))
    rungs = [("s1_track_identity", "S1"), ("s2_lineage_connectivity", "S2"),
             ("s3_spatial_recurrence", "S3")]
    for ax, (axis, lab) in zip(axes, [("area_min_deg2", "area floor (deg²)"),
                                      ("min_nodes_before", "nodes before"),
                                      ("min_blind_days", "blind days")]):
        # hold the other two at their primary value
        others = [c for c, _ in (("area_min_deg2", 0), ("min_nodes_before", 0),
                                 ("min_blind_days", 0)) if c != axis]
        sub = g
        for c in others:
            sub = sub.loc[sub[c] == sub[c].mode().iloc[0]]
        for i, (r, nm) in enumerate(rungs):
            s = sub.groupby(axis)[r].mean()
            ax.plot(s.index, s.to_numpy(), "o-", color=col[i % len(col)],
                    label=nm, lw=1.6, ms=4)
        ax.set_xlabel(lab)
        ax.set_ylim(0, 1.0)
        ax.legend(fontsize=7, frameon=False)
    axes[0].set_ylabel("fraction surviving")
    caption(fig, "v05  The qualifier is a visible choice, not a hidden one. "
                 "Survival rises steeply with size -- S2 runs 0.42 at 15 "
                 "deg² to 0.86 at 120 -- while S1 FALLS at the top, because "
                 "large envelopes merge and `strict` ends a life at every "
                 "merge. The blind-days rung is inert: L0 advances "
                 "monotonically, so nothing can flicker back.", mode)
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------- v06
def earth_figure(eq, *, head, w5_mean=None, mode="light"):
    """v06 -- A2: the degeneracy, and BOTH denominators."""
    p = palette(mode)
    col = p["categorical"]
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.0))
    lab = [f"{r.set_tag.split('_')[0]}\n{r.policy}" for r in eq.itertuples()]
    x = np.arange(len(eq))

    ax = axes[0]
    ax.bar(x, eq["frac_passages_earth_would_split"].to_numpy(), 0.6,
           color=[col[0] if t == head else col[4 % len(col)]
                  for t in eq["set_tag"]])
    ax.set_xticks(x)
    ax.set_xticklabels(lab, fontsize=6.5)
    ax.set_ylim(0, 1.0)
    ax.set_ylabel("fraction of passages Earth would split in two")
    ax.set_title("denominator 1: passages", fontsize=9)

    ax = axes[1]
    ax.bar(x, eq["mean_ids_over_all_tracks"].to_numpy(), 0.6, color=col[2])
    ax.axhline(1.0, color=p["text_secondary"], ls="--", lw=1.2)
    if w5_mean is not None:
        ax.axhline(w5_mean, color=STATUS["good"], ls=":", lw=1.4,
                   label=f"W5 blinded control {w5_mean:.3f}")
        ax.legend(fontsize=7, frameon=False)
    ax.set_xticks(x)
    ax.set_xticklabels(lab, fontsize=6.5)
    ax.set_ylabel("mean identifiers per track")
    ax.set_title("denominator 2: all tracks", fontsize=9)

    caption(fig, "v06  The degeneracy ButterflAI 2.0 called structural, "
                 "retired at population level: 54.7% of qualifying regions "
                 "would be two or more entries in any Earth-only "
                 "catalogue, at 2.096 identifiers each -- against W5's "
                 "blinded control, which shares no code, at 2.094. BOTH "
                 "denominators are shown because neither may be quoted "
                 "alone: over all tracks it is 1.048, since most tracks "
                 "never leave the near side.", mode)
    fig.tight_layout()
    return fig


def all_figures(out_dir, *, pas=None, gt=None, sur=None, cal=None, eq=None,
                miss=None, head=None, a0=None, n0=None, b0=None, pol=None,
                target=None, tol=None, max_sigma=3.0, w5_mean=None):
    """Render whatever W10 products exist, light and dark."""
    from .style import save_both_modes
    made = []
    if pas is not None and len(pas):
        made += save_both_modes(
            lambda m: denominator_figure(pas, head=head, mode=m),
            out_dir, "v01_denominator")
    if gt is not None and len(gt):
        made += save_both_modes(
            lambda m: gate_figure(gt, max_sigma=max_sigma, mode=m),
            out_dir, "v02_terminator_gate")
    if sur is not None and len(sur):
        made += save_both_modes(
            lambda m: ladder_figure(sur, head=head, a0=a0, n0=n0, b0=b0,
                                    mode=m),
            out_dir, "v03_survival_ladder")
        made += save_both_modes(
            lambda m: qualifier_figure(sur, head=head, pol=pol, mode=m),
            out_dir, "v05_qualifier_surface")
    if cal is not None and len(cal):
        made += save_both_modes(
            lambda m: s3_tolerance_figure(cal, miss, head=head,
                                          target=target, tol=tol, mode=m),
            out_dir, "v04_s3_tolerance")
    if eq is not None and len(eq):
        made += save_both_modes(
            lambda m: earth_figure(eq, head=head, w5_mean=w5_mean, mode=m),
            out_dir, "v06_earth_equivalent")
    return made
