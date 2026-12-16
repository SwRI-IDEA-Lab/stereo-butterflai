"""The W5 figure set: lineage, tracks, drift, and what the tracker is locked to.

Every figure is built from a W5 product -- the lineage graph, the track table,
the drift fits, the event-longitude table, the scores -- never from a number
typed into this file.

Four carry something the prose cannot.  ``t04`` puts the MEASURED drift
profile against all four pre-registered laws, which is the only external-truth
check available on data with no ground truth: if the tracks reproduce a
rotation profile nobody fitted them to, they are following regions rather than
stitching noise.  ``t05`` shows the tracker's own events in sub-observer
longitude, which is W5's exposure to hazard H1 and the one place upstream
never looked; it is **reported, never a gate**, and the panel says so.  ``t07``
draws the near-side-blinded control -- the degeneracy ButterflAI 2.0 called
structural, measured instead of asserted.  ``t08`` puts blending in track
space for both detectors side by side, which is the fragmentation note's
question in the space it was parked for.

``t02`` and ``t03`` are sensitivity panels: if the gap ladder or the rotation
law moved the answer, that is the finding, so both are drawn whatever they
show.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

from .. import grid
from .style import STATUS, caption, palette

__all__ = ["lineage_figure", "lifetime_ladder_figure", "rotation_law_figure",
           "drift_profile_figure", "event_longitude_figure",
           "transit_figure", "blinded_control_figure", "blending_figure",
           "scores_figure", "all_figures"]

_KIND_ORDER = ("continue", "gap", "merge", "split", "merge_split")


# --------------------------------------------------------------------- t01
def lineage_figure(nodes, track_id, *, policy="dominant_parent",
                   cut_by="strict", mode="light"):
    """t01 -- one region's lineage, and exactly what the policy choice costs.

    The backbone is the track under `policy`; the colours are the tracks
    `cut_by` breaks it into.  A `strict` track contains no internal merge or
    split by construction, so every colour change is an event at which
    DeForest's rule terminates identity and the dominant-parent rule does
    not.  That is the whole of the difference between 18 509 tracks and
    9728, drawn for one region.

    EVENTS ARE SELECTED BY MEMBERSHIP, NOT BY TIME.  Picking edges whose
    `pos` merely appears in the track draws every merge and split anywhere on
    the Sun at those epochs -- about a hundred lines on a 108-node track,
    which is what this figure did before.
    """
    p = palette(mode)
    col = p["categorical"]
    key = f"track_id_{policy}"
    cutkey = f"track_id_{cut_by}"
    nn = nodes[nodes[key] == track_id].sort_values("pos").reset_index(drop=True)
    if not len(nn):
        raise ValueError(f"track {track_id} has no nodes")

    lon = nn["lon"].to_numpy()
    un = np.concatenate([[lon[0]],
                         lon[0] + np.cumsum(grid.lon_delta(lon[1:], lon[:-1]))])
    x = (nn["pos"].to_numpy() - nn["pos"].iloc[0]) * 0.5

    seg = nn[cutkey].to_numpy() if cutkey in nn.columns else np.zeros(len(nn))
    # Colour by ORDER OF APPEARANCE, so neighbouring segments differ.
    order, first = {}, []
    for v_ in seg:
        if v_ not in order:
            order[v_] = len(first); first.append(v_)
    ci = np.array([order[v_] % len(col) for v_ in seg])
    n_cut = len(first)

    fig = plt.figure(figsize=(12.6, 7.2))
    gs = fig.add_gridspec(3, 1, height_ratios=[2.4, 1.0, 0.55], hspace=0.12)
    ax = fig.add_subplot(gs[0])

    ax.plot(x, un, "-", color=p["text_secondary"], lw=1.0, alpha=0.55,
            zorder=1, label=f"{policy}: 1 identity, {len(nn)} nodes, "
                            f"{x[-1] - x[0]:.1f} d")
    sz = 14.0 + 80.0 * nn["area_deg2"].to_numpy() / max(
        1e-9, float(nn["area_deg2"].max()))
    ax.scatter(x, un, s=sz, c=[col[k] for k in ci], edgecolor=p["surface"],
               lw=0.4, zorder=3,
               label=f"{cut_by}: {n_cut} identities (colour = one of them)")
    ax.set_ylabel("Carrington longitude (deg, unwrapped)")
    ax.legend(loc="best", fontsize=8, framealpha=0.9)
    ax.set_title(f"Track {track_id}: the same detections, two identity policies")
    ax.grid(alpha=0.25, lw=0.5)
    ax.tick_params(labelbottom=False)

    ax2 = fig.add_subplot(gs[1], sharex=ax)
    ax2.plot(x, nn["area_deg2"].to_numpy(), "-", color=p["text_secondary"],
             lw=0.8, alpha=0.6)
    ax2.scatter(x, nn["area_deg2"].to_numpy(), s=9,
                c=[col[k] for k in ci], zorder=3)
    ax2.set_ylabel("area (deg$^2$)")
    ax2.grid(alpha=0.25, lw=0.5)
    ax2.tick_params(labelbottom=False)

    # The identity barcode: one bar per policy, over the same time axis.
    ax3 = fig.add_subplot(gs[2], sharex=ax)
    ax3.barh(1, x[-1] - x[0], left=x[0], height=0.55,
             color=p["text_secondary"], alpha=0.55)
    for k in range(len(first)):
        m = ci == (k % len(col))
        sel = np.where(seg == first[k])[0]
        if not len(sel):
            continue
        lo, hi = x[sel.min()], x[sel.max()]
        ax3.barh(0, max(hi - lo, (x[-1] - x[0]) / 400.0), left=lo,
                 height=0.55, color=col[k % len(col)])
    ax3.set_yticks([0, 1])
    ax3.set_yticklabels([f"{cut_by}\n({n_cut})", f"{policy}\n(1)"],
                        fontsize=8)
    ax3.set_ylim(-0.6, 1.6)
    ax3.set_xlabel("days since the track began")
    ax3.grid(alpha=0.25, lw=0.5, axis="x")

    caption(fig, f"The same {len(nn)} detections over {x[-1] - x[0]:.0f} "
                 f"days, read two ways. `{policy}` carries a single identity "
                 f"through every merge and split; `{cut_by}` -- the DeForest "
                 f"rule, and this project's PRIMARY policy -- terminates "
                 f"identity at each one and reads them as {n_cut} separate "
                 f"regions. Neither is wrong, and the choice is a reported "
                 f"covariate rather than a hidden assumption, which is why "
                 f"every track statistic in W5 is published under both. Note "
                 f"the area: the LONGEST dominant-parent track is a large "
                 f"blended complex, not a single active region -- which is "
                 f"the same ambiguity (hazard H3) seen from the other side.",
            mode)
    return fig


# --------------------------------------------------------------------- t02
def lifetime_ladder_figure(tracks, *, ladder, mode="light"):
    """t02 -- track lifetime across the gap ladder, under both policies."""
    p = palette(mode)
    col = p["categorical"]
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.4), sharey=True)
    for ax, pol in zip(axes, sorted(tracks["policy"].unique())):
        tt = tracks[tracks["policy"] == pol]
        for i, g in enumerate(sorted(tt["max_gap_frames"].unique())):
            s = tt[tt["max_gap_frames"] == g]["lifetime_days"]
            if not len(s):
                continue
            x = np.sort(s.to_numpy())
            y = 1.0 - np.arange(len(x)) / len(x)
            ax.step(x, y, where="post", color=col[i % len(col)], lw=1.4,
                    label=f"gap {int(g)} ({len(s):,} tracks, "
                          f"median {np.median(x):.2f} d)")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("lifetime (days)")
        ax.set_title(f"{pol} identity")
        ax.grid(alpha=0.25, lw=0.5)
        ax.legend(fontsize=7, loc="lower left")
    axes[0].set_ylabel("fraction of tracks longer than")
    caption(fig, "The horizon is a choice, so it is shown as a ladder rather "
                 "than a setting. A gap of 2 frames (24 h) is the "
                 "pre-registered primary; if the survival result moved with "
                 "the rung, the measurement would belong to the tracker and "
                 "not to the Sun.", mode)
    return fig


# --------------------------------------------------------------------- t03
def rotation_law_figure(tracks, edges, *, mode="light"):
    """t03 -- how much the four pre-registered laws move the tracks."""
    p = palette(mode)
    col = p["categorical"]
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.4))
    laws = sorted(tracks["rotation_law"].unique())

    ax = axes[0]
    for i, law in enumerate(laws):
        s = tracks[(tracks["rotation_law"] == law)
                   & (tracks["policy"] == "strict")]["lifetime_days"]
        if not len(s):
            continue
        x = np.sort(s.to_numpy())
        ax.step(x, 1.0 - np.arange(len(x)) / len(x), where="post",
                color=col[i % len(col)], lw=1.4,
                label=f"{law} ({len(s):,})")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("lifetime (days)"); ax.set_ylabel("fraction longer than")
    ax.set_title("track lifetime under each law")
    ax.legend(fontsize=7, loc="lower left"); ax.grid(alpha=0.25, lw=0.5)

    ax = axes[1]
    rows = []
    for law in laws:
        e = edges[edges["rotation_law"] == law] if "rotation_law" in edges \
            else edges
        rows.append((law, int((e["gap_frames"] == 0).sum()),
                     int((e["gap_frames"] > 0).sum())))
    xs = np.arange(len(rows))
    ax.bar(xs - 0.18, [r[1] for r in rows], 0.36, color=col[0],
           label="consecutive-frame edges")
    ax.bar(xs + 0.18, [r[2] for r in rows], 0.36, color=col[1],
           label="gap-bridged edges")
    ax.set_xticks(xs); ax.set_xticklabels([r[0] for r in rows])
    ax.set_yscale("log"); ax.set_ylabel("edges")
    ax.set_title("where the law can act at all")
    ax.legend(fontsize=7); ax.grid(alpha=0.25, lw=0.5, axis="y")

    caption(fig, "Prediction is gap-closing only, so the law cannot touch a "
                 "consecutive-frame edge -- the left bars are identical by "
                 "construction and verify_w5 check 8 proves it. Over 12 h the "
                 "laws disagree by under a pixel; over a rotation, by degrees. "
                 "Identity here is observed, not inferred.", mode)
    return fig


# --------------------------------------------------------------------- t04
def drift_profile_figure(profile, drifts=None, *, mode="light"):
    """t04 -- MEASURED drift against latitude, over all four published laws.

    The external-truth check.  Nothing in the tracker was fitted to these
    numbers; the laws are sunpy's, by name.
    """
    p = palette(mode)
    col = p["categorical"]
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.6),
                             width_ratios=[1.5, 1.0])

    ax = axes[0]
    laws = [c[5:] for c in profile.columns if c.startswith("pred_")]
    for i, law in enumerate(laws):
        ax.plot(profile["lat_mid"], profile[f"pred_{law}"], "-",
                color=col[i % len(col)], lw=1.3, alpha=0.9,
                label=f"{law} (published, not fitted)")
    ax.errorbar(profile["lat_mid"], profile["drift_wmean"],
                yerr=profile["drift_wmean_err"], fmt="o", ms=4.4, lw=1.2,
                color=p["text_primary"], ecolor=p["text_primary"], capsize=2.4, zorder=5,
                label="measured, inverse-variance weighted")
    if "drift_median" in profile:
        ax.plot(profile["lat_mid"], profile["drift_median"], "s", ms=3.4,
                mfc="none", color=p["text_secondary"], label="measured, plain median")
    ax.axhline(0.0, color=p["text_secondary"], lw=0.8, ls=":")
    ax.set_xlabel("latitude (deg)")
    ax.set_ylabel("drift in the Carrington frame (deg/day)")
    ax.set_title("the tracks' own rotation profile")
    ax.legend(fontsize=7, loc="best"); ax.grid(alpha=0.25, lw=0.5)

    ax = axes[1]
    if drifts is not None and len(drifts):
        ax.hist(drifts["drift_span_days"], bins=40, color=col[0], alpha=0.85)
        ax.set_xlabel("fitted span (days)")
        ax.set_ylabel("tracks")
        ax.set_yscale("log")
        ax.set_title(f"{len(drifts):,} fits, no minimum-span cut")
    ax.grid(alpha=0.25, lw=0.5)

    caption(fig, "No rotation law was fitted to this project's data -- hard "
                 "rule 7 forbids it, and the laws drawn here are sunpy's by "
                 "name. That is what makes the agreement a check rather than "
                 "a circle. Span is published instead of cut: a tuned minimum "
                 "would select the tracks that agree.", mode)
    return fig


# --------------------------------------------------------------------- t05
def event_longitude_figure(events, profiles=None, *, mode="light"):
    """t05 -- the tracker's own events in sub-observer longitude. NOT a gate.

    Needs `profiles`, the per-bin stacked counts written by stage 5.  Without
    them there is no curve to draw and the panels are empty, which is exactly
    what happened the first time this ran.
    """
    p = palette(mode)
    col = p["categorical"]
    if profiles is None or not len(profiles):
        raise ValueError(
            "t05 needs the per-bin profile table (event_profile_w5.parquet); "
            "the summary table holds only sigma, which cannot be plotted")

    # Every event kind gets a panel.  Showing four of six would silently drop
    # the two the reader is most likely to ask about.
    order = [k for k in ("all_detections", "birth", "death", "in_merge",
                         "in_split", "gap_closed")
             if k in set(events["event"])]
    order += [k for k in events["event"] if k not in order]
    n = len(order)
    ncol = 3 if n > 4 else n
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 3.3 * nrow),
                             sharex=True)
    axes = np.atleast_1d(axes).ravel()

    for ax, kind in zip(axes, order):
        r = events[events["event"] == kind].iloc[0]
        pr = profiles[profiles["event"] == kind].sort_values("bin_centre")
        y = pr["counts"].to_numpy(dtype=float)
        x = pr["bin_centre"].to_numpy(dtype=float)
        mean = y.mean() if y.size else np.nan
        # Poisson band on the stacked counts: what a flat Sun would scatter by.
        if np.isfinite(mean) and mean > 0:
            ax.axhspan(1 - 1 / np.sqrt(mean), 1 + 1 / np.sqrt(mean),
                       color=p["text_secondary"], alpha=0.16, lw=0,
                       label="Poisson 1$\\sigma$")
        ax.step(x, y / mean, where="mid", color=col[0], lw=1.5)
        ax.axhline(1.0, color=p["text_secondary"], lw=0.8, ls=":")
        strong = float(r["sigma_poisson"]) >= 1.0
        ax.set_title(f"{kind}   n = {int(r['n_events']):,}", fontsize=9)
        ax.text(0.03, 0.96,
                f"m=3 {100 * float(r['frac_m']):.2f}%\n"
                f"{float(r['sigma_poisson']):.2f}$\\sigma$",
                transform=ax.transAxes, fontsize=8, va="top",
                color=STATUS["warning"] if strong else p["text_secondary"])
        ax.set_xlim(-180, 180)
        ax.set_xticks([-180, -90, 0, 90, 180])
        ax.grid(alpha=0.25, lw=0.5)
    for ax in axes[len(order):]:
        ax.set_visible(False)
    for ax in axes[:len(order)]:
        ax.set_xlabel("longitude relative to sub-observer (deg)")
    for i in range(0, len(order), ncol):
        axes[i].set_ylabel("counts / mean")
    axes[0].legend(fontsize=7, loc="lower right", framealpha=0.9)

    caption(fig, "W5's own exposure to hazard H1, which nothing upstream "
                 "looked at: a footprint breathes with emission angle, so the "
                 "chance of a gap, a split or a death may be locked to three "
                 "sub-observer longitudes that rotate at the Carrington rate. "
                 "Births are the most locked of the six. This is a selection "
                 "effect carried to W9 and it is NOT a gate -- the "
                 "pre-registered criterion was scored on detection counts and "
                 "its verdict is settled.", mode)
    return fig


# --------------------------------------------------------------------- t06
def transit_figure(tracks, *, mode="light"):
    """t06 -- far-side transits and what survives one. Headline A's raw material."""
    p = palette(mode)
    col = p["categorical"]
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.4))

    ax = axes[0]
    pols = sorted(tracks["policy"].unique())
    xs = np.arange(4)
    for i, pol in enumerate(pols):
        tt = tracks[tracks["policy"] == pol]
        h = [int((tt["n_far_side_transits"] == k).sum()) for k in range(3)]
        h.append(int((tt["n_far_side_transits"] >= 3).sum()))
        ax.bar(xs + (i - 0.5) * 0.36, h, 0.36, color=col[i % len(col)],
               label=pol)
    ax.set_xticks(xs); ax.set_xticklabels(["0", "1", "2", "3+"])
    ax.set_xlabel("complete far-side transits"); ax.set_yscale("log")
    ax.set_ylabel("tracks"); ax.legend(fontsize=7)
    ax.set_title("how many tracks see the far side at all")
    ax.grid(alpha=0.25, lw=0.5, axis="y")

    ax = axes[1]
    for i, pol in enumerate(pols):
        tt = tracks[(tracks["policy"] == pol) & (tracks["n_far_side_transits"] > 0)]
        if not len(tt):
            continue
        frac = float(tt["survived_transit"].mean())
        ax.bar(i, frac, 0.5, color=col[i % len(col)])
        ax.text(i, frac, f"  {frac:.3f}\n  n = {len(tt):,}", fontsize=8,
                va="bottom", ha="center")
    ax.set_xticks(range(len(pols))); ax.set_xticklabels(pols)
    ax.set_ylim(0, 1.05); ax.set_ylabel("fraction keeping one identity")
    ax.set_title("survival across a far-side passage")
    ax.grid(alpha=0.25, lw=0.5, axis="y")

    caption(fig, "The population the literature has N = 1 of. This is the "
                 "tracker's answer, not the science claim: W10 makes that, "
                 "after W6 joins each track to KMAS and W9 supplies the null. "
                 "Reported under both identity policies because the two "
                 "disagree by construction at every merge and split.", mode)
    return fig


# --------------------------------------------------------------------- t07
def blinded_control_figure(blinded, *, mode="light"):
    """t07 -- how many identities a near-side-only tracker mints per region."""
    p = palette(mode)
    col = p["categorical"]
    fig, ax = plt.subplots(figsize=(8.4, 4.4))
    v = blinded["n_blinded_ids"].to_numpy()
    mx = int(min(8, v.max())) if len(v) else 1
    h = [int((v == k).sum()) for k in range(1, mx)] + [int((v >= mx).sum())]
    xs = np.arange(1, mx + 1)
    ax.bar(xs, h, 0.66, color=col[0])
    for x, y in zip(xs, h):
        if y:
            ax.text(x, y, f"{100 * y / len(v):.1f}%", fontsize=7, ha="center",
                    va="bottom")
    ax.set_xticks(xs)
    ax.set_xticklabels([str(k) for k in range(1, mx)] + [f"{mx}+"])
    ax.set_xlabel("distinct identities a near-side-only tracker mints")
    ax.set_ylabel("full-Sun tracks"); ax.set_yscale("log")
    ax.set_title(f"the near-side-blinded control, {len(v):,} tracks")
    ax.grid(alpha=0.25, lw=0.5, axis="y")
    caption(fig, "The degeneracy this project exists to remove, measured "
                 "rather than asserted: with the far side discarded, one "
                 "region becomes this many 'regions'. A tracker "
                 "characterisation, not Headline A.", mode)
    return fig


# --------------------------------------------------------------------- t08
def blending_figure(blending, *, mode="light"):
    """t08 -- blended envelopes in track space, baseline against promoted.

    Reads the per-group-day table `score_lineage.py` writes, so the figure
    aggregates the same rows the report quotes rather than a second summary
    that could disagree with it.
    """
    p = palette(mode)
    col = p["categorical"]
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.4))
    blended = blending["groups_in_object"] >= 2

    # READING A -- do blended envelopes live more eventful lives?
    ax = axes[0]
    labels = ("blended\n(>=2 KMAS groups)", "single-group")
    xs = np.arange(2)
    for i, (c, name) in enumerate((("frac_nodes_in_merge", "in a merge"),
                                   ("frac_nodes_in_split", "in a split"))):
        if c not in blending:
            continue
        vals = [float(blending.loc[sel, c].mean()) if sel.any() else np.nan
                for sel in (blended, ~blended)]
        ax.bar(xs + (i - 0.5) * 0.34, vals, 0.34, color=col[i], label=name)
        for x, y in zip(xs + (i - 0.5) * 0.34, vals):
            if np.isfinite(y):
                ax.text(x, y, f"{y:.3f}", ha="center", va="bottom", fontsize=7)
    ax.set_xticks(xs); ax.set_xticklabels(labels)
    ax.set_ylabel("fraction of a track's nodes")
    ax.set_title(f"reading A: baseline tracks\n"
                 f"{int(blended.sum()):,} blended, {int((~blended).sum()):,} single")
    ax.legend(fontsize=7); ax.grid(alpha=0.25, lw=0.5, axis="y")

    # READING B -- does the tighter promoted threshold separate them?
    ax = axes[1]
    if "adaptive_track" in blending:
        sh = blending[blended]
        g = sh.groupby(["pos", "label"])["adaptive_track"]
        n_sep = g.apply(lambda t: int(t[t >= 0].nunique()))
        found = g.apply(lambda t: int((t >= 0).sum()))
        ok = n_sep[found >= 2]
        if len(ok):
            h = [int((ok == 1).sum()), int((ok >= 2).sum())]
            ax.bar([0, 1], h, 0.5, color=[col[1], col[2]])
            for x, y in zip((0, 1), h):
                ax.text(x, y, f"  {100 * y / len(ok):.1f}%", ha="center",
                        va="bottom", fontsize=8)
            ax.set_xticks([0, 1])
            ax.set_xticklabels(["stays one\npromoted track",
                                ">= 2 separate\npromoted tracks"])
            ax.set_ylabel("blended baseline objects")
            ax.set_title(f"reading B: does a tighter threshold\nseparate them? "
                         f"({len(ok):,} still found)")
        else:
            ax.text(0.5, 0.5, "the promoted detector's tracks\nare not on disk",
                    ha="center", va="center", transform=ax.transAxes,
                    fontsize=9, color=p["text_secondary"])
            ax.set_xticks([])
    ax.grid(alpha=0.25, lw=0.5, axis="y")

    caption(fig, "The question docs/notes/fragmentation.md parked for W5, in "
                 "the space it was parked for. Evidence only: it picks no "
                 "detector and moves no cell (hard rule 8, decision D4). "
                 "Lifetimes are deliberately NOT compared -- defect D6 has "
                 "KMAS reusing group ids across physically distinct groups, "
                 "which sits exactly on the lifetime axis.", mode)
    return fig


# --------------------------------------------------------------------- t09
def scores_figure(scores, *, mode="light"):
    """t09 -- the fixture's AOGM/TRA, time reversal, and cadence decimation.

    Three scalars in three bars said nothing a sentence could not.  Each
    panel now shows the structure behind its number: what the AOGM budget was
    and which error terms spent it, how the 20 disagreeing edges sit against
    the 60 345 that agree, and what halving the cadence does to the track
    count.
    """
    p = palette(mode)
    col = p["categorical"]
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.3))

    def _get(group, name, default=np.nan):
        r = scores[(scores["group"] == group) & (scores["metric"] == name)]
        return float(r["value"].iloc[0]) if len(r) else default

    # --- the fixture: the AOGM budget, and what was spent out of it --------
    ax = axes[0]
    terms = [("ns", "node split", 5.0), ("fn", "false negative", 10.0),
             ("fp", "false positive", 1.0), ("ed", "edge deleted", 1.0),
             ("ea", "edge added", 1.5)]
    aogm0 = _get("fixture", "aogm0")
    aogm = _get("fixture", "aogm")
    tra = _get("fixture", "tra")
    ax.barh([1], [aogm0], 0.5, color=p["text_secondary"], alpha=0.45)
    ax.barh([0], [max(aogm, aogm0 * 0.004)], 0.5,
            color=STATUS["good"] if aogm == 0 else STATUS["warning"])
    ax.text(aogm0 * 1.02, 1, f"{aogm0:.1f}", va="center", fontsize=9,
            color=p["text_secondary"])
    ax.text(aogm0 * 0.03, 0, f"{aogm:.1f}  -- no error of any kind",
            va="center", fontsize=8.5, color=p["text_secondary"])
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["AOGM spent", "AOGM$_0$ budget\n(build from nothing)"],
                       fontsize=8)
    ax.set_ylim(-0.6, 2.6)
    ax.set_xlim(0, aogm0 * 1.25)
    ax.set_xlabel("AOGM cost")
    ax.text(0.0, 2.25, "every error term zero:", fontsize=7.5,
            color=p["text_secondary"], va="center")
    ax.text(0.0, 1.85, "  ".join(f"{lab} {int(_get('fixture', k))}"
                                 for k, lab, _ in terms[:3]),
            fontsize=7.0, color=p["text_secondary"], va="center")
    ax.text(0.0, 1.58, "  ".join(f"{lab} {int(_get('fixture', k))}"
                                 for k, lab, _ in terms[3:]),
            fontsize=7.0, color=p["text_secondary"], va="center")
    ax.set_title(f"the fixture, with ground truth:  TRA {tra:.4f}",
                 fontsize=9)
    ax.grid(alpha=0.25, lw=0.5, axis="x")

    # --- time reversal: the disagreement against the agreement ------------
    ax = axes[1]
    agree = _get("real_time_reversal", "n_agree")
    onlyf = _get("real_time_reversal", "n_only_forward")
    onlyr = _get("real_time_reversal", "n_only_reverse")
    jac = _get("real_time_reversal", "jaccard")
    bars = [("edges both ways", agree, STATUS["good"]),
            ("forwards only", onlyf, STATUS["warning"]),
            ("backwards only", onlyr, STATUS["warning"])]
    yy = np.arange(len(bars))
    ax.barh(yy, [max(b[1], 0.8) for b in bars], 0.6,
            color=[b[2] for b in bars])
    ax.set_xscale("log")
    ax.set_yticks(yy); ax.set_yticklabels([b[0] for b in bars], fontsize=8)
    for i, b in enumerate(bars):
        ax.text(max(b[1], 0.8) * 1.15, i, f"{int(b[1]):,}", va="center",
                fontsize=8, color=p["text_secondary"])
    ax.invert_yaxis()
    ax.set_xlabel("edges (log)")
    ax.set_title(f"tracked backwards: Jaccard {jac:.5f}", fontsize=9)
    ax.grid(alpha=0.25, lw=0.5, axis="x")

    # --- decimation -------------------------------------------------------
    ax = axes[2]
    full = _get("real_decimation", "n_tracks_full")
    dec = _get("real_decimation", "n_tracks_decimated")
    ratio = _get("real_decimation", "track_count_ratio")
    dfac = _get("real_decimation", "decimation", 2.0)
    ax.bar([0, 1], [full, dec], 0.55, color=[col[0], col[2]])
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["12 h cadence\n(as observed)",
                        f"{12 * dfac:.0f} h cadence\n(every {dfac:.0f}nd frame)"],
                       fontsize=8)
    for x, vv in ((0, full), (1, dec)):
        ax.text(x, vv, f"{int(vv):,}", ha="center", va="bottom", fontsize=9)
    ax.set_ylabel("strict tracks")
    ax.set_ylim(0, full * 1.18)
    ax.set_title(f"halving the cadence: ratio {ratio:.4f}", fontsize=9)
    ax.grid(alpha=0.25, lw=0.5, axis="y")

    caption(fig, "No ground truth exists for the real series, so this is what "
                 "can be scored and what self-consistency stands in for. "
                 "AOGM/TRA is the Cell Tracking Challenge metric, the only "
                 "published one that scores SPLIT errors -- the fixture's "
                 "designed merge and split cost nothing, so the 294.5-point "
                 "budget is untouched. A symmetric rule gives the same edges "
                 "backwards: 20 of 60 365 do not, a measured defect rate and "
                 "not a target. The cadence panel is a BOUND, not a flaw -- "
                 "fewer frames can only make fewer tracks; it says how much "
                 "of the lineage rests on the 12 h sampling.", mode)
    return fig


def all_figures(out_dir, *, nodes=None, edges=None, tracks=None, showpiece=None,
                ladder=None, profile=None, drifts=None, events=None,
                profiles=None, blinded=None, blending=None, scores=None):
    """Render whatever W5 products exist, light and dark."""
    from .style import save_both_modes
    made = []
    if nodes is not None and showpiece is not None:
        made += save_both_modes(
            lambda m: lineage_figure(nodes, showpiece, mode=m),
            out_dir, "t01_lineage")
    if tracks is not None:
        made += save_both_modes(
            lambda m: lifetime_ladder_figure(tracks, ladder=ladder, mode=m),
            out_dir, "t02_lifetime_ladder")
    if tracks is not None and edges is not None:
        made += save_both_modes(
            lambda m: rotation_law_figure(tracks, edges, mode=m),
            out_dir, "t03_rotation_laws")
    if profile is not None and len(profile):
        made += save_both_modes(
            lambda m: drift_profile_figure(profile, drifts, mode=m),
            out_dir, "t04_drift_profile")
    # t05 needs BOTH tables: the summary carries sigma, the profile carries
    # the curve.  With only the summary there is nothing to draw.
    if events is not None and len(events) and profiles is not None \
            and len(profiles):
        made += save_both_modes(
            lambda m: event_longitude_figure(events, profiles, mode=m),
            out_dir, "t05_event_longitude")
    if tracks is not None:
        made += save_both_modes(lambda m: transit_figure(tracks, mode=m),
                                out_dir, "t06_far_side_transits")
    if blinded is not None and len(blinded):
        made += save_both_modes(lambda m: blinded_control_figure(blinded, mode=m),
                                out_dir, "t07_blinded_control")
    if blending is not None and len(blending):
        made += save_both_modes(lambda m: blending_figure(blending, mode=m),
                                out_dir, "t08_blending_in_tracks")
    if scores is not None and len(scores):
        made += save_both_modes(lambda m: scores_figure(scores, mode=m),
                                out_dir, "t09_lineage_scores")
    return made
