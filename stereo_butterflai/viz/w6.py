"""The W6 figure set: the repaired reference, the cross-link, the score.

Every figure is built from a W6 product -- the observing-day record, the
cross-link table, the recurrence assertions, the score and its calibration,
the leakage profile, the mu correction -- never from a number typed into this
file.

Three carry something the prose cannot.  ``k01`` shows defect D29 as a
picture: a no-group day written as a zero row at the origin lands on a single
Carrington longitude, which is the coordinate Headline B lives in.  ``k05``
puts the score's calibration against emission angle beside the near-limb
band, because a score that is well calibrated at disk centre and badly
calibrated at the limb will be wrong wherever the far side is.  ``k06`` draws
the leakage test in the same units as W3's gate and W5's events, so the three
numbers can be read off one another -- and says on its face that it decides
nothing.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt

from .style import STATUS, caption, palette

__all__ = ["observing_days_figure", "recall_figure", "blending_figure",
           "recurrence_figure", "calibration_figure", "leakage_figure",
           "drift_mu_figure", "all_figures"]


# --------------------------------------------------------------------- k01
def observing_days_figure(days, links=None, *, mode="light"):
    """k01 -- defect D29: a day with no observation, written as a zero row."""
    p = palette(mode)
    col = p["categorical"]
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.0))

    ax = axes[0]
    vc = days["verdict"].value_counts()
    order = [k for k in ("observed", "not_observed", "ambiguous")
             if k in vc.index]
    colours = {"observed": col[2], "not_observed": STATUS["critical"],
               "ambiguous": STATUS["warning"]}
    bars = ax.bar(range(len(order)), [int(vc[k]) for k in order], 0.62,
                  color=[colours[k] for k in order])
    for b, k in zip(bars, order):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height(),
                f"{int(vc[k])}", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([k.replace("_", "\n") for k in order])
    ax.set_ylabel("calendar days")
    ax.set_title("the KMAS observing-day record")
    ax.grid(alpha=0.25, lw=0.5, axis="y")

    ax = axes[1]
    if links is not None and len(links):
        lon = links["lon"].to_numpy(dtype=float)
        ax.hist(lon, bins=np.linspace(0, 360, 73), color=col[0], alpha=0.85,
                label="real group-days")
    ax.axvline(0.0, color=STATUS["critical"], lw=2.0,
               label="where the D29 zero rows sat")
    ax.set_xlim(0, 360)
    ax.set_xlabel("Carrington longitude (deg)")
    ax.set_ylabel("group-days")
    ax.set_title("and where the phantom rows landed")
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.25, lw=0.5)

    caption(fig, "A KMAS day with no groups is written as a single row of "
                 "literal zeros at (lat 0, lon 0) with a null id -- a VALID "
                 "coordinate, so a NaN test passes it. 131 such rows entered "
                 "W4's recall denominator at a Carrington-FIXED longitude. "
                 "Defect D15's shape in a different file.", mode)
    return fig


# --------------------------------------------------------------------- k02
def recall_figure(curve, *, published=None, mode="light"):
    """k02 -- completeness against emission angle to the WINNING observer."""
    p = palette(mode)
    col = p["categorical"]
    fig, ax = plt.subplots(figsize=(8.4, 4.4))
    x = curve["mu_mid"].to_numpy() if "mu_mid" in curve else np.arange(len(curve))
    ok = curve["n"].to_numpy() > 0
    ax.errorbar(x[ok], curve["recall"].to_numpy()[ok],
                yerr=curve["recall_err"].to_numpy()[ok],
                marker="o", ms=4, lw=1.4, color=col[0], capsize=2,
                label="W6, from the stored label cube")
    if published is not None:
        ax.axhline(published, color=col[1], ls="--", lw=1.2,
                   label=f"W4 as published ({published:.4f})")
    for xi, n in zip(x[ok], curve["n"].to_numpy()[ok]):
        ax.text(xi, 0.02, f"{int(n)}", fontsize=6, ha="center",
                transform=ax.get_xaxis_transform())
    ax.set_xlabel(r"$\mu$ to the winning observer")
    ax.set_ylabel("recall of KMAS group-days")
    ax.set_ylim(0, 1.02)
    ax.set_title("near-side completeness, with the counts behind each point")
    ax.legend(fontsize=7, frameon=False, loc="lower right")
    ax.grid(alpha=0.25, lw=0.5)
    caption(fig, "Recall against emission angle to the WINNING observer -- "
                 "never against distance from the sub-Earth point, and never "
                 "against longitude: the near side rotates at exactly the "
                 "Carrington rate, which is hazard H1's period. RECALL ONLY; "
                 "an EUV detection with no sunspot group is spotless plage.",
            mode)
    return fig


# --------------------------------------------------------------------- k03
def blending_figure(links, *, mode="light"):
    """k03 -- how many KMAS groups share one EUV object, per detector."""
    p = palette(mode)
    col = p["categorical"]
    fig, ax = plt.subplots(figsize=(8.4, 4.4))
    rec = links.loc[links["recovered"].astype(bool)]
    dets = sorted(rec["detector"].unique())
    width = 0.8 / max(len(dets), 1)
    for i, det in enumerate(dets):
        g = rec.loc[rec["detector"] == det]
        # One cell per detector: the primary of each, so the comparison is
        # between two operating points and not between two ladders.
        cell = g.loc[g["rung"] == (1.9 if det == "baseline" else 3.0)]
        cell = cell.loc[cell["min_area_deg2"] == 15.0]
        if not len(cell):
            cell = g
        v = cell["groups_in_object"].to_numpy()
        mx = 4
        h = [float((v == k).mean()) for k in range(1, mx)] + \
            [float((v >= mx).mean())]
        ax.bar(np.arange(1, mx + 1) + (i - (len(dets) - 1) / 2) * width,
               h, width, color=col[i], label=det)
    ax.set_xticks(range(1, 5))
    ax.set_xticklabels(["1", "2", "3", "4+"])
    ax.set_xlabel("KMAS groups inside one EUV object, same epoch")
    ax.set_ylabel("fraction of recovered group-days")
    ax.set_title("blending, measured in link space")
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.25, lw=0.5, axis="y")
    caption(fig, "Multiplicity is a measurement, not a problem: OUTLINE "
                 "section 0 asks for it explicitly. A blended envelope is "
                 "also what makes a recurrence assertion unsafe, which is "
                 "why purity is a column on every assertion.", mode)
    return fig


# --------------------------------------------------------------------- k04
def recurrence_figure(rec, *, mode="light"):
    """k04 -- the recurrence assertions, by policy and by purity."""
    p = palette(mode)
    col = p["categorical"]
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.0))

    ax = axes[0]
    if rec is not None and len(rec):
        pols = sorted(rec["policy"].unique())
        allc = [int((rec["policy"] == k).sum()) for k in pols]
        cln = [int(((rec["policy"] == k) & rec["clean"].astype(bool)).sum())
               for k in pols]
        xs = np.arange(len(pols))
        ax.bar(xs - 0.18, allc, 0.34, color=col[3], label="all assertions")
        ax.bar(xs + 0.18, cln, 0.34, color=col[0],
               label="clean (purity = 1, PUBLISHED)")
        for x, a, c in zip(xs, allc, cln):
            ax.text(x - 0.18, a, str(a), ha="center", va="bottom", fontsize=7)
            ax.text(x + 0.18, c, str(c), ha="center", va="bottom", fontsize=7)
        ax.set_xticks(xs)
        ax.set_xticklabels(pols)
    else:
        ax.text(0.5, 0.5, "no assertions", ha="center", va="center",
                transform=ax.transAxes)
    ax.set_ylabel("assertions")
    ax.set_title("KMAS identities asserted to be one region")
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.25, lw=0.5, axis="y")

    ax = axes[1]
    if rec is not None and len(rec):
        v = rec["rotations_apart"].to_numpy(dtype=float)
        cl = rec["clean"].to_numpy(dtype=bool)
        bins = np.linspace(1, max(2.0, float(np.nanmax(v))), 20)
        ax.hist(v, bins=bins, color=col[3], alpha=0.7, label="all")
        ax.hist(v[cl], bins=bins, color=col[0], alpha=0.9, label="clean")
        ax.set_xlabel("Carrington rotations between the two sightings")
        ax.set_ylabel("assertions")
        ax.legend(fontsize=7, frameon=False)
    else:
        ax.text(0.5, 0.5, "no assertions", ha="center", va="center",
                transform=ax.transAxes)
    ax.set_title("how far apart the two identities are")
    ax.grid(alpha=0.25, lw=0.5)

    caption(fig, "NOT A SURVIVAL RATE. A link exists only where identity "
                 "already carried across the passage, so the failures produce "
                 "no link at all -- defect D26's shape exactly. The published "
                 "product is the purity = 1 subset, named in the "
                 "pre-registration before the run.", mode)
    return fig


# --------------------------------------------------------------------- k05
def calibration_figure(cal, nearlimb=None, *, mode="light"):
    """k05 -- is the score calibrated where the viewing is worst?"""
    p = palette(mode)
    col = p["categorical"]
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.0))

    ax = axes[0]
    for i, (pol, g) in enumerate(cal.groupby("policy")):
        ok = g["n"].to_numpy() > 0
        x = 0.5 * (g["mu_lo"].to_numpy() + g["mu_hi"].to_numpy())
        ax.plot(x[ok], g["mean_score"].to_numpy()[ok], "o-", ms=3.5, lw=1.3,
                color=col[i], label=f"{pol}: predicted")
        ax.errorbar(x[ok], g["observed_rate"].to_numpy()[ok],
                    yerr=g["observed_err"].to_numpy()[ok], fmt="s--", ms=3.5,
                    lw=1.1, color=col[i], alpha=0.65, capsize=2,
                    label=f"{pol}: observed")
    ax.set_xlabel(r"$\mu$ to the winning observer")
    ax.set_ylabel("P(has a sunspot group)")
    ax.set_title("score calibration against emission angle")
    ax.legend(fontsize=6.5, frameon=False)
    ax.grid(alpha=0.25, lw=0.5)

    ax = axes[1]
    for i, (pol, g) in enumerate(cal.groupby("policy")):
        ok = g["n"].to_numpy() > 0
        x = 0.5 * (g["mu_lo"].to_numpy() + g["mu_hi"].to_numpy())
        ax.plot(x[ok], g["calibration_gap"].to_numpy()[ok], "o-", ms=3.5,
                lw=1.3, color=col[i], label=pol)
    ax.axhline(0.0, color=p.get("fg", "0.3"), lw=0.8, ls=":")
    if nearlimb:
        ax.axvspan(0.0, float(nearlimb), color=STATUS["warning"], alpha=0.16,
                   label="the near-limb band (mitigation 2)")
    ax.set_xlabel(r"$\mu$ to the winning observer")
    ax.set_ylabel("predicted - observed")
    ax.set_title("the calibration gap")
    ax.legend(fontsize=6.5, frameon=False)
    ax.grid(alpha=0.25, lw=0.5)

    caption(fig, "Near-limb near-side objects are the only population seen "
                 "under far-side-like geometry AND labelled by KMAS, so they "
                 "are the only place the far-side extrapolation can be "
                 "checked. A gap that widens toward the limb is a score that "
                 "will be wrong wherever the far side is.", mode)
    return fig


# --------------------------------------------------------------------- k06
def leakage_figure(lk, prof=None, *, mode="light"):
    """k06 -- does the score still know where the observers are?"""
    p = palette(mode)
    col = p["categorical"]
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.0))

    ax = axes[0]
    labels = [f"{r.quantity}\n{r.policy}" for r in lk.itertuples(index=False)]
    # frac_m_ref, not frac_m: both rows of a policy are then divided by the
    # RAW profile's level, so the bars are on one scale.  Plotting frac_m
    # drew the residual bar 68% taller than its amplitude warranted, which
    # is defect D34 made into a picture.
    # NOT `col`: that name is the palette's categorical list, used below.
    frac_col = "frac_m_ref" if "frac_m_ref" in lk.columns else "frac_m"
    vals = 100 * lk[frac_col].to_numpy(dtype=float)
    cols = [STATUS["warning"] if "raw" in q else col[0]
            for q in lk["quantity"]]
    ax.barh(range(len(vals)), vals, 0.6, color=cols)
    for i, (v, s) in enumerate(zip(vals, lk["sigma_shuffle"])):
        ax.text(v, i, f"  {v:.2f}%  ({float(s):.2f}$\\sigma$)", va="center",
                fontsize=7)
    ax.set_yticks(range(len(vals)))
    ax.set_yticklabels(labels, fontsize=7)
    ax.set_xlabel("m = 3 amplitude, % of the RAW profile's mean"
                  if frac_col == "frac_m_ref"
                  else "m = 3 amplitude, % of the mean")
    ax.set_title("REPORTED, NOT A GATE")
    ax.grid(alpha=0.25, lw=0.5, axis="x")

    ax = axes[1]
    if prof is not None and len(prof):
        for i, (q, g) in enumerate(prof.groupby("quantity")):
            g = g.sort_values("bin_centre")
            v = g["mean_value"].to_numpy(dtype=float)
            if np.isfinite(v).sum() < 3:
                continue
            ax.plot(g["bin_centre"], v - np.nanmean(v), lw=1.3, color=col[i],
                    label=q)
        ax.legend(fontsize=6.5, frameon=False)
    ax.set_xlabel(r"longitude $-$ $L_0$ (deg)")
    ax.set_ylabel("score, mean-removed")
    ax.set_xlim(0, 360)
    ax.set_title("the profile behind the number")
    ax.grid(alpha=0.25, lw=0.5)

    caption(fig, "Mitigation 3: after conditioning on emission angle, does "
                 "the score still depend on longitude - L0? Both bars of a "
                 "policy share the RAW profile's denominator, so the pair is "
                 "comparable (D34); they are NOT comparable with W5's "
                 "count-normalised events, and that comparison is withdrawn. "
                 "The sigma is unaffected by the choice. It DECIDES NOTHING "
                 "-- a selection effect handed to W9.", mode)
    return fig


# --------------------------------------------------------------------- k07
def drift_mu_figure(corr, prof=None, sep=None, *, mode="light"):
    """k07 -- the emission-angle systematic, and the profile with it removed."""
    p = palette(mode)
    col = p["categorical"]
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.0))

    ax = axes[0]
    ok = corr["n_tracks"].to_numpy() > 0
    ax.errorbar(corr["mu_mid"].to_numpy()[ok],
                corr["residual_median"].to_numpy()[ok],
                yerr=corr["residual_err"].to_numpy()[ok],
                marker="o", ms=4, lw=1.4, color=STATUS["critical"], capsize=2)
    ax.axhline(0.0, color=p.get("fg", "0.3"), lw=0.8, ls=":")
    if sep is not None and "allen_minus_howard" in sep.columns:
        d = float(abs(sep["allen_minus_howard"]).max())
        ax.axhspan(-d, d, color=col[2], alpha=0.18,
                   label=f"the allen-howard separation ({d:.3f} deg/day)")
        ax.legend(fontsize=6.5, frameon=False)
    ax.set_xlabel(r"$\mu$ to the winning observer")
    ax.set_ylabel("drift residual (deg/day)")
    ax.set_title("the systematic W5 measured and W6 removes")
    ax.grid(alpha=0.25, lw=0.5)

    ax = axes[1]
    if prof is not None and len(prof):
        ok = prof["n_tracks"].to_numpy() > 0
        ax.plot(prof["lat_mid"].to_numpy()[ok],
                prof["drift_median_raw"].to_numpy()[ok], "s--", ms=3.5,
                lw=1.1, color=col[3], alpha=0.75, label="raw (W5)")
        ax.plot(prof["lat_mid"].to_numpy()[ok],
                prof["drift_median_corrected"].to_numpy()[ok], "o-", ms=4,
                lw=1.4, color=col[0], label="mu-corrected (W6)")
        for i, law in enumerate([c for c in prof.columns
                                 if c.startswith("pred_")]):
            ax.plot(prof["lat_mid"].to_numpy()[ok],
                    prof[law].to_numpy()[ok], lw=0.9, ls=":",
                    color=col[(i + 4) % len(col)], label=law[5:])
    ax.set_xlabel("latitude (deg)")
    ax.set_ylabel("drift (deg/day)")
    ax.set_title("the profile, before and after")
    ax.legend(fontsize=6, frameon=False, ncol=2)
    ax.grid(alpha=0.25, lw=0.5)

    caption(fig, "W5 measured a swing locked to emission angle that is ten "
                 "times the allen-howard separation at the equator, so W6 "
                 "removes it before W10 compares anything. No functional form "
                 "is imposed and no rotation rate is published; `allen` is "
                 "listed because W5 listed it, and is NOT a sunspot law "
                 "(defect D24).", mode)
    return fig


def all_figures(out_dir, *, days=None, links=None, recall=None, rec=None,
                cal=None, nearlimb=None, lk=None, prof=None, corr=None,
                dprof=None, sep=None, published_recall=None):
    """Render whatever W6 products exist, light and dark."""
    from .style import save_both_modes
    made = []
    if days is not None and len(days):
        made += save_both_modes(
            lambda m: observing_days_figure(days, links, mode=m),
            out_dir, "k01_observing_days")
    if recall is not None and len(recall):
        made += save_both_modes(
            lambda m: recall_figure(recall, published=published_recall,
                                    mode=m),
            out_dir, "k02_recall_vs_mu")
    if links is not None and len(links):
        made += save_both_modes(lambda m: blending_figure(links, mode=m),
                                out_dir, "k03_blending")
    if rec is not None:
        made += save_both_modes(lambda m: recurrence_figure(rec, mode=m),
                                out_dir, "k04_recurrence")
    if cal is not None and len(cal):
        made += save_both_modes(
            lambda m: calibration_figure(cal, nearlimb, mode=m),
            out_dir, "k05_score_calibration")
    if lk is not None and len(lk):
        made += save_both_modes(lambda m: leakage_figure(lk, prof, mode=m),
                                out_dir, "k06_score_leakage")
    if corr is not None and len(corr):
        made += save_both_modes(
            lambda m: drift_mu_figure(corr, dprof, sep, mode=m),
            out_dir, "k07_drift_mu")
    return made
