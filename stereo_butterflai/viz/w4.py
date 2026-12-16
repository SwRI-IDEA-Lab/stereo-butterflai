"""The W4 figure set: detection, the catalogue, the wrap, and KMAS recall.

Every figure is built from a W4 product -- the catalogue, the detection
ledger, the benchmark table, a frame of the conditioned cube -- never from a
number typed into this file.

Three carry something the prose cannot: ``h04`` measures what longitude
wrap-around actually costs, which OUTLINE section 4 calls a small genuine
contribution and which no published catalogue reports; ``h05`` shows that the
one-observer wedge mask removed *finite* pixels rather than NaN, so it was
never dead code; and ``h08`` draws recall against emission angle beside recall
against sub-Earth distance, so the confound in the second is visible instead
of described.

``h06`` (baseline vs the adaptive upgrade across the ladder) and ``h07``
(sigma_field against time) belong to W4 stage 5 and are deliberately absent
until it runs -- an empty panel would imply a comparison nobody has made.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

from .. import grid
from .style import STATUS, caption, palette


# --------------------------------------------------------------------- h01
def detected_frame_figure(contrast, labels_by_cell, t_obs, level,
                          primary=(1.9, 15.0), mode="light"):
    """h01 -- one frame at the primary cell, the other cells as contours."""
    p = palette(mode)
    fig, axes = plt.subplots(2, 1, figsize=(12.6, 7.4),
                             height_ratios=[1.0, 1.0])
    lon, lat = grid.working_lon(), grid.working_lat()
    band = np.abs(lat) <= 60.0

    ax = axes[0]
    im = ax.pcolormesh(lon, lat[band], contrast[band], shading="nearest",
                       cmap="magma", vmin=0.0, vmax=3.0, rasterized=True)
    fig.colorbar(im, ax=ax, label=r"conditioned contrast  $C=I/(Q\epsilon)$",
                 pad=0.01)
    ax.set_ylabel("latitude (deg)")
    ax.set_title(f"{str(t_obs)[:16]} -- the conditioned field",
                 loc="left", fontsize=9)
    ax.set_xlim(0, 360)
    ax.grid(False)

    ax = axes[1]
    ax.pcolormesh(lon, lat[band], contrast[band], shading="nearest",
                  cmap="Greys_r", vmin=0.0, vmax=3.0, rasterized=True)
    order = sorted(labels_by_cell, key=lambda c: (-c[0], -c[1]))
    handles = []
    for k, cell in enumerate(order):
        lab = labels_by_cell[cell]
        col = p["categorical"][k % len(p["categorical"])]
        lw = 2.0 if tuple(cell) == tuple(primary) else 0.9
        ax.contour(lon, lat[band], (lab[band] > 0).astype(float),
                   levels=[0.5], colors=[col], linewidths=lw)
        n = int(lab.max())
        handles.append(Line2D([], [], color=col, lw=lw,
                              label=f"{cell[0]}x / {cell[1]:.0f} deg2"
                                    f"  ({n} objects)"
                                    f"{'   PRIMARY' if tuple(cell) == tuple(primary) else ''}"))
    ax.legend(handles=handles, frameon=False, fontsize=7.5, ncol=3,
              loc="upper center", bbox_to_anchor=(0.5, -0.16))
    ax.set_xlabel("Carrington longitude (deg)")
    ax.set_ylabel("latitude (deg)")
    ax.set_title("every ladder cell on the same frame", loc="left", fontsize=9)
    ax.set_xlim(0, 360)
    ax.grid(False)

    caption(fig, f"The PIXEL sets are nested -- binary closing and opening "
                 f"are both monotone, so a looser rung keeps everything a "
                 f"tighter one found. The OBJECT identities are not: "
                 f"lowering the threshold can merge two regions into one, "
                 f"which is why the counts across cells do not simply add "
                 f"up and why each cell is detected and stored separately "
                 f"rather than derived from another. The threshold here is "
                 f"{level:.3f}, measured from this frame's own band median "
                 f"-- never an absolute DN/s level (hard rule 2) and never "
                 f"1.0 on a conditioned field (defect D17).", mode)
    return fig


# --------------------------------------------------------------------- h02
def counts_in_time_figure(cat, quiet, mode="light"):
    """h02 -- counts and area against time per licensed cell, with the drift.

    Three stacked panels rather than a twin axis: the house style forbids two
    y-scales in one frame, and here it would also invite reading a
    coincidence between the count and the quiet-Sun level as a relationship.
    """
    p = palette(mode)
    fig, axes = plt.subplots(3, 1, figsize=(12.0, 8.2), sharex=True)
    lic = cat[cat["licensed"]]
    cells = sorted({(r, f) for r, f in zip(lic["rung"], lic["min_area_deg2"])},
                   key=lambda c: (c[0], c[1]))

    for k, (r, f) in enumerate(cells):
        g = lic[(lic["rung"] == r) & (lic["min_area_deg2"] == f)]
        by = g.groupby("rotation")
        col = p["categorical"][k % len(p["categorical"])]
        prim = (r, f) == (1.9, 15.0)
        axes[0].plot(by.size().index, by.size().values, lw=2.4 if prim else 1.2,
                     color=col, label=f"{r}x / {f:.0f} deg2"
                                      f"{'  PRIMARY' if prim else ''}")
        axes[1].plot(by["area_deg2"].sum().index,
                     by["area_deg2"].sum().values / 1e3,
                     lw=2.4 if prim else 1.2, color=col)

    axes[0].set_ylabel("objects per rotation")
    axes[0].set_title("Detections track the cycle, at every licensed cell",
                      loc="left", fontsize=9)
    axes[0].legend(frameon=False, fontsize=7.5, ncol=3)
    axes[1].set_ylabel(r"total area per rotation ($10^3$ deg$^2$)")

    ax = axes[2]
    ax.plot(quiet["rotation"], quiet["quiet_sun"], lw=1.8,
            color=STATUS["serious"])
    ax.set_ylabel("quiet-Sun level (DN/s)")
    ax.set_xlabel("Carrington rotation")
    ax.set_title("defect D4 / hazard H2: the level the thresholds are "
                 "measured against", loc="left", fontsize=9)
    first = float(quiet["quiet_sun"].iloc[0])
    last = float(quiet["quiet_sun"].iloc[-1])
    peak = float(quiet["quiet_sun"].max())
    ax.annotate(f"{first:.0f} -> {last:.0f} DN/s across the window "
                f"({100*(1-last/first):.1f}%), peaking at {peak:.0f}",
                xy=(0.02, 0.12), xycoords="axes fraction", fontsize=8,
                color=p["text_secondary"])

    caption(fig, f"Over the SCIENCE window the rotation-median quiet Sun "
                 f"falls {first:.0f} -> {last:.0f} DN/s, "
                 f"{100*(1-last/first):.0f}%. Defect D4 quotes a larger fall "
                 f"(373 -> 215 DN/s) because it spans more than this window; "
                 f"the two are not the same measurement and this figure "
                 f"shows only what it plots. Either way no threshold here is "
                 f"absolute -- counts rise and fall with the cycle instead, "
                 f"which is what a detector should show once the instrument "
                 f"trend has been divided out.", mode)
    return fig


# --------------------------------------------------------------------- h03
def area_distribution_figure(cat, mode="light"):
    """h03 -- the area distribution per cell, and where each floor bites."""
    p = palette(mode)
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.4))
    cells = sorted({(r, f) for r, f in zip(cat["rung"], cat["min_area_deg2"])},
                   key=lambda c: (c[0], c[1]))
    bins = np.logspace(np.log10(3.0), np.log10(3000.0), 60)

    for k, (r, f) in enumerate(cells):
        g = cat[(cat["rung"] == r) & (cat["min_area_deg2"] == f)]
        ok = bool(g["licensed"].iloc[0])
        col = p["categorical"][k % len(p["categorical"])]
        ax = axes[0] if f == 4.0 else axes[1]
        ax.hist(g["area_deg2"], bins=bins, histtype="step", lw=2.0,
                color=col, ls="-" if ok else ":",
                label=f"{r}x  median {g['area_deg2'].median():.1f}"
                      f"{'' if ok else '   NOT licensed'}")
    for ax, f in zip(axes, (4.0, 15.0)):
        ax.axvline(f, color=STATUS["critical"], ls="--", lw=1.4)
        ax.text(f * 1.08, ax.get_ylim()[1] * 0.55, f"floor {f:.0f} deg2",
                fontsize=7.5, color=STATUS["critical"], rotation=90)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel(r"object area (deg$^2$)")
        ax.set_title(f"area floor {f:.0f} deg$^2$", loc="left", fontsize=9)
        ax.legend(frameon=False, fontsize=7.5)
    axes[0].set_ylabel("objects")

    caption(fig, "At the 4 deg2 floor the distribution piles up against the "
                 "floor itself, so those cells are dominated by objects at "
                 "the detection limit -- which is also why the gate found "
                 "them hardest. At 15 deg2 the floor sits well below the "
                 "mode, so the cell measures regions rather than its own "
                 "threshold.", mode)
    return fig


# --------------------------------------------------------------------- h04
def wrap_figure(cat, strip_lon, strip_lat, strip_joined, strip_split,
                mode="light"):
    """h04 -- what longitude wrap-around actually costs.

    OUTLINE section 4: wrap-around is unaddressed across the entire
    literature, so circular padding here is a small genuine contribution.
    This figure is that contribution's size, measured rather than argued.
    """
    p = palette(mode)
    fig = plt.figure(figsize=(12.6, 7.0))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05])

    ax = fig.add_subplot(gs[0, :])
    # The two labellings must be told apart at a glance, so the constant-
    # padding pieces get DIFFERENT fills.  Drawing both in one colour, as a
    # first version of this figure did, hides exactly the split the panel
    # exists to show.
    labs = sorted(set(np.unique(strip_split[strip_split > 0])) - {0})
    for k, L in enumerate(labs):
        ax.pcolormesh(strip_lon, strip_lat,
                      np.where(strip_split == L, 1.0, np.nan),
                      shading="nearest", vmin=0, vmax=1,
                      cmap=plt.matplotlib.colors.ListedColormap(
                          [p["categorical"][k % len(p["categorical"])]]),
                      rasterized=True)
    ax.contour(strip_lon, strip_lat, (strip_joined > 0).astype(float),
               levels=[0.5], colors=[p["text_primary"]], linewidths=2.0)
    ax.axvline(0.0, color=STATUS["critical"], lw=1.6, ls="--")
    ax.text(1.0, strip_lat[-1] - 2, "Carrington 0/360", fontsize=7.5,
            color=STATUS["critical"])
    n_j = len(np.unique(strip_joined[strip_joined > 0]))
    n_s = len(labs)
    ax.legend(handles=[
        Line2D([], [], color=p["text_primary"], lw=2.0,
               label=f"circular padding (this project): {n_j} object"),
        *[Line2D([], [], color=p["categorical"][k % len(p["categorical"])],
                 lw=6, label=f"constant padding, piece {k+1}")
          for k in range(n_s)]],
        frameon=False, fontsize=7.5, loc="upper left")
    ax.set_title(f"the same pixels: {n_j} object with circular padding, "
                 f"{n_s} with constant padding",
                 loc="left", fontsize=9)
    ax.set_xlabel("longitude relative to the seam (deg)")
    ax.set_ylabel("latitude (deg)")
    occupied = strip_lon[(strip_joined > 0).any(axis=0)]
    if occupied.size:
        pad = 6.0
        ax.set_xlim(occupied.min() - pad, occupied.max() + pad)
    ax.grid(False)

    ax = fig.add_subplot(gs[1, 0])
    cells = sorted({(r, f) for r, f in zip(cat["rung"], cat["min_area_deg2"])},
                   key=lambda c: (c[0], c[1]))
    # Coloured by AREA FLOOR, because the floor is the explanatory variable:
    # a higher floor keeps only larger objects, and larger objects span more
    # longitude.  Colouring by cell would have made that pattern arbitrary.
    labels, fracs, cols = [], [], []
    for r, f in cells:
        g = cat[(cat["rung"] == r) & (cat["min_area_deg2"] == f)]
        labels.append(f"{r}x/{f:.0f}")
        fracs.append(100.0 * g["straddles_seam"].mean())
        base = p["categorical"][0] if f == 15.0 else p["categorical"][1]
        cols.append(base if bool(g["licensed"].iloc[0]) else p["text_secondary"])
    ax.bar(labels, fracs, color=cols)
    for x, v in enumerate(fracs):
        ax.text(x, v + 0.07, f"{v:.2f}%", ha="center", fontsize=7.5,
                color=p["text_secondary"])
    ax.legend(handles=[
        Line2D([], [], color=p["categorical"][1], lw=6, label="4 deg2 floor"),
        Line2D([], [], color=p["categorical"][0], lw=6, label="15 deg2 floor"),
        Line2D([], [], color=p["text_secondary"], lw=6, label="not licensed")],
        frameon=False, fontsize=7.5, loc="upper left")
    ax.set_ylim(0, max(fracs) * 1.35)
    ax.set_ylabel("objects straddling the seam (%)")
    ax.set_title("the cost rises WITH the floor", loc="left", fontsize=9)
    ax.tick_params(axis="x", labelrotation=30)

    ax = fig.add_subplot(gs[1, 1])
    pr = cat[cat["primary"]]
    bins = np.logspace(np.log10(10.0), np.log10(3000.0), 40)
    ax.hist(pr.loc[~pr["straddles_seam"], "area_deg2"], bins=bins,
            histtype="step", lw=2.0, color=p["categorical"][0],
            label="does not straddle", density=True)
    ax.hist(pr.loc[pr["straddles_seam"], "area_deg2"], bins=bins,
            histtype="step", lw=2.0, color=STATUS["critical"],
            label=f"straddles ({int(pr['straddles_seam'].sum())} objects)",
            density=True)
    ax.set_xscale("log")
    ax.set_xlabel(r"object area (deg$^2$)")
    ax.set_ylabel("density")
    ms = pr.loc[pr["straddles_seam"], "area_deg2"].median()
    mo = pr.loc[~pr["straddles_seam"], "area_deg2"].median()
    ax.axvline(ms, color=STATUS["critical"], ls=":", lw=1.3)
    ax.axvline(mo, color=p["categorical"][0], ls=":", lw=1.3)
    ax.set_title(f"straddlers are {ms/mo:.1f}x larger in median area "
                 f"({ms:.0f} vs {mo:.0f} deg$^2$)", loc="left", fontsize=9)
    ax.legend(frameon=False, fontsize=7.5)

    caption(fig, "The straddling fraction rises WITH the area floor, not "
                 "against it: a higher floor keeps only the larger objects, "
                 "and larger objects span more longitude. So constant "
                 "padding does not lose a random few per cent -- it halves "
                 "the biggest regions in the catalogue and doubles their "
                 "count, which is exactly the population an active-longitude "
                 "statistic is most sensitive to.", mode)
    return fig


# --------------------------------------------------------------------- h05
def wedge_figure(frames, mode="light"):
    """h05 -- the three one-observer frames, and what the mask removed.

    ``frames`` is a list of dicts with contrast, mask, date, observer, cutoff
    and the finite-pixel count.
    """
    p = palette(mode)
    n = len(frames)
    fig, axes = plt.subplots(n, 1, figsize=(12.2, 2.5 * n + 0.8), squeeze=False)
    lon, lat = grid.working_lon(), grid.working_lat()
    band = np.abs(lat) <= 60.0

    for ax, fr in zip(axes[:, 0], frames):
        ax.pcolormesh(lon, lat[band], fr["contrast"][band], shading="nearest",
                      cmap="magma", vmin=0.0, vmax=3.0, rasterized=True)
        m = np.broadcast_to(fr["mask"], fr["contrast"].shape)[band]
        ax.contourf(lon, lat[band], m.astype(float), levels=[0.5, 1.5],
                    colors=["none"], hatches=["////"])
        ax.contour(lon, lat[band], m.astype(float), levels=[0.5],
                   colors=[STATUS["critical"]], linewidths=1.6)
        ax.set_ylabel("lat (deg)")
        ax.set_xlim(0, 360)
        ax.grid(False)
        ax.set_title(f"{fr['date']} -- {fr['observer']} missing, cutoff "
                     f"{fr['cutoff']:.1f} deg;  {fr['above_floor_pct']:.1f}% "
                     f"of the wedge carries ABOVE-FLOOR signal in the raw "
                     f"frame;  {fr['n_finite']} pixels survive into the "
                     f"conditioned field and are removed",
                     loc="left", fontsize=9)
    axes[-1, 0].set_xlabel("Carrington longitude (deg)")

    caption(fig, "Hatched is the region geometry says no observer imaged, and "
                 "the three frames are NOT alike. On 2012-03-25 and "
                 "2013-03-11 it is mostly dead. On 2011-10-27 the compositor "
                 "wrote above-floor, structured-looking values across more "
                 "than a third of it -- defect D15 at a larger scale than W1 "
                 "found it, and impossible to tell from real emission "
                 "without the geometry. Two gaps rather than one is correct "
                 "here: with Earth missing, STEREO-A and B sit ~210 deg "
                 "apart and their union leaves two. The frames are kept and "
                 "flagged, never dropped.", mode)
    return fig


# --------------------------------------------------------------------- h08
def kmas_recall_figure(summ_mu, summ_dist, cells, mode="light"):
    """h08 -- recall against emission angle, and against the confounded axis.

    The sub-Earth panel is drawn BESIDE the mu panel rather than instead of
    it, because the confound is the point: the near side rotates in
    Carrington longitude at exactly the Carrington rate -- hazard H1's period
    -- so a recall curve against sub-Earth distance is measuring the thing
    Headline B is trying to detect.
    """
    p = palette(mode)
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.4))

    for ax, summ, xlab, title in (
            (axes[0], summ_mu, r"$\mu$ to the WINNING observer",
             "recall vs emission angle  -- the curve W9 reads"),
            (axes[1], summ_dist, "distance from the sub-Earth point (deg)",
             "recall vs sub-Earth distance  -- CONFOUNDED")):
        x = np.arange(len(summ))
        ok = summ["n"] > 0
        ax.errorbar(x[ok], summ.loc[ok, "recall"],
                    yerr=summ.loc[ok, "recall_err"], fmt="-o", lw=1.8, ms=5,
                    color=p["categorical"][0], capsize=3)
        for xi, (_, s) in zip(x[ok], summ[ok].iterrows()):
            ax.annotate(f"n={int(s['n'])}", (xi, s["recall"]),
                        textcoords="offset points", xytext=(0, -14),
                        ha="center", fontsize=7, color=p["text_secondary"])
        ax.set_xticks(x)
        ax.set_xticklabels([str(b) for b in summ["bin"]], fontsize=7,
                           rotation=30)
        ax.set_xlabel(xlab)
        ax.set_ylim(0.80, 1.0)
        ax.set_title(title, loc="left", fontsize=9)
    axes[0].set_ylabel("recall")
    axes[1].text(0.03, 0.06, "the near side rotates at exactly the\n"
                             "Carrington rate -- hazard H1's period",
                 transform=axes[1].transAxes, fontsize=7.5,
                 color=STATUS["critical"])

    ax = axes[2]
    lab = [f"{r}x/{f:.0f}" for r, f, _n, _rec, _lic in cells]
    val = [rec for _r, _f, _n, rec, _lic in cells]
    col = [p["categorical"][0] if lic else p["text_secondary"]
           for _r, _f, _n, _rec, lic in cells]
    ax.bar(lab, val, color=col)
    for x, (v, lic) in enumerate(zip(val, [c[4] for c in cells])):
        ax.text(x, v + 0.004, f"{v:.3f}", ha="center", fontsize=7.5,
                color=p["text_secondary"])
    ax.set_ylim(0.85, 1.0)
    ax.set_ylabel("recall")
    ax.set_title("recall falls as the cell tightens  (the two 4 deg2 cells "
                 "at 1.9x and 2.2x tie)", loc="left", fontsize=9)
    ax.tick_params(axis="x", labelrotation=30)

    caption(fig, "RECALL ONLY. A KMAS sunspot group is a region that was "
                 "definitely there; an EUV detection with no group is "
                 "spotless plage, NOT a false positive, and no precision "
                 "number is computable from this. Recall is nearly flat in "
                 "emission angle, which is what a selection function needs; "
                 "the dip at disk centre rests on thousands of groups and is "
                 "most likely a KMAS selection effect, not ours.", mode)
    return fig


# --------------------------------------------------------------------- h09
def completeness_figure(summ_b, summ_a, cells_b, cells_a, mode="light"):
    """h09 -- what the promotion costs: completeness, both detectors.

    Drawn because the promotion's gate margin and its completeness point in
    OPPOSITE directions, and a report that showed only h06 would be showing
    half of it.  Both curves are on ONE y-axis here, unlike h06's two, because
    recall against a fixed external reference IS the same quantity for both
    detectors -- it is the one axis on which they are directly comparable.

    The ladders still differ, so the right-hand panel labels each bar with its
    own detector's rung and never interleaves them.
    """
    p = palette(mode)
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.4),
                             gridspec_kw={"width_ratios": [1.0, 1.15]})

    ax = axes[0]
    for summ, lab, col in ((summ_b, "baseline, 1.9x / 15 deg2",
                            p["categorical"][0]),
                           (summ_a, "promoted adaptive, k=3.0 / 15 deg2",
                            p["categorical"][1])):
        x = np.arange(len(summ))
        ok = summ["n"] > 0
        ax.errorbar(x[ok], summ.loc[ok, "recall"],
                    yerr=summ.loc[ok, "recall_err"], fmt="-o", lw=1.8, ms=5,
                    color=col, capsize=3, label=lab)
        ax.set_xticks(x)
        ax.set_xticklabels([str(b) for b in summ["bin"]], fontsize=7,
                           rotation=30)
    ax.set_xlabel(r"$\mu$ to the WINNING observer")
    ax.set_ylabel("recall")
    ax.set_ylim(0.0, 1.0)
    ax.legend(fontsize=7.5, loc="lower left", framealpha=0.9)
    ax.set_title("both curves are nearly FLAT -- and one of them is much "
                 "lower", loc="left", fontsize=9)

    ax = axes[1]
    labs = ([f"{r}x/{f:.0f}" for r, f, _rec in cells_b]
            + [f"k={r}/{f:.0f}" for r, f, _rec in cells_a])
    vals = [rec for _r, _f, rec in cells_b] + [rec for _r, _f, rec in cells_a]
    cols = ([p["categorical"][0]] * len(cells_b)
            + [p["categorical"][1]] * len(cells_a))
    ax.bar(labs, vals, color=cols)
    for x, v in enumerate(vals):
        ax.text(x, v + 0.012, f"{v:.3f}", ha="center", fontsize=7,
                color=p["text_secondary"])
    ax.axvline(len(cells_b) - 0.5, color=p["text_secondary"], lw=0.8,
               ls="--")
    ax.set_ylim(0.0, 1.05)
    ax.set_ylabel("recall")
    ax.set_title("every adaptive cell is less complete than every baseline "
                 "cell", loc="left", fontsize=9)
    ax.tick_params(axis="x", labelrotation=35)

    caption(fig, "RECALL ONLY, and it selected nothing: the promoted primary "
                 "was fixed by stage 5's pre-registered gate before this "
                 "number existed. The promotion is a verdict about an "
                 "observer-locked systematic; completeness is a different "
                 "property, measured here rather than inherited from the "
                 "baseline. W9 must carry whichever curve belongs to the "
                 "catalogue it reads.", mode)
    return fig


def upgrade_gate_figure(g_up, g_base, gate_max_sigma, promoted, mode="light"):
    """h06 -- baseline vs adaptive across each detector's own ladder.

    Built in the g02 style, and deliberately NOT as one shared x-axis: the two
    detectors do not share a ladder.  The baseline's cells are threshold
    multiples of the band median; the upgrade's are ``mu + k*sigma``.  Drawing
    them on one axis as though 1.9x and k=3.0 were the same rung is the
    comparison this figure exists to avoid making.

    What IS shared is the horizontal line -- the pre-registered criterion,
    unchanged -- and that is the whole content of the comparison.
    """
    p = palette(mode)
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.5),
                             gridspec_kw={"width_ratios": [1.0, 1.0, 1.15]})

    for ax, (g, title, lab) in zip(axes[:2], (
            (g_base, "baseline: multiple of the band median", "rung"),
            (g_up, "adaptive upgrade: $\\mu + k\\sigma$", "k"))):
        if g is None or not len(g):
            ax.text(0.5, 0.5, "not run", ha="center", va="center",
                    transform=ax.transAxes, color=p["text_secondary"])
            ax.set_title(title, loc="left", fontsize=9)
            continue
        s_ = g.sort_values([lab, "min_area"])
        labels = []
        for x, (_, r) in enumerate(s_.iterrows()):
            ok = bool(r.sigma_poisson <= gate_max_sigma)
            ax.bar(x, r.sigma_poisson, 0.76,
                   color=STATUS["good"] if ok else STATUS["critical"])
            labels.append(f"{r[lab]:g}{'x' if lab == 'rung' else ''}"
                          f"/{r.min_area:.0f}")
        ax.axhline(gate_max_sigma, color=p["text_primary"], ls="--", lw=1.4)
        # headroom, so the criterion line is never flush with the frame and a
        # cell that only just passes is still visibly below it
        ax.set_ylim(0.0, max(1.18 * gate_max_sigma,
                             1.12 * float(s_.sigma_poisson.max())))
        ax.set_xticks(range(len(labels)))
        ax.set_xticklabels(labels, rotation=90, fontsize=7)
        n_ok = int((s_.sigma_poisson <= gate_max_sigma).sum())
        ax.set_title(f"{title}\n{n_ok} of {len(s_)} cells pass",
                     loc="left", fontsize=9)
        ax.set_ylabel("spurious observer-locked $m{=}3$  "
                      "($\\sigma$, Poisson)")
        ax.set_xlabel(f"{'rung' if lab == 'rung' else 'k'} / area floor "
                      "(deg$^2$)")

    # The criterion that actually decided, stated as text rather than drawn as
    # a fourth bar chart nobody can read.
    ax = axes[2]
    ax.axis("off")
    verdict = "PROMOTED" if promoted else "NOT PROMOTED"
    col = STATUS["good"] if promoted else STATUS["warning"]
    ax.text(0.0, 0.96, "the pre-registered promotion rule", fontsize=9.5,
            color=p["text_primary"], weight="bold", va="top")
    ax.text(0.0, 0.86, "gate_cells $\\geq$ 5  AND  recovery $\\geq$ 0.5",
            fontsize=9, color=p["text_primary"], va="top", family="monospace")
    def _score(g):
        if g is None or not len(g):
            return 0, 0
        return int((g.sigma_poisson <= gate_max_sigma).sum()), int(len(g))
    n_up, t_up = _score(g_up)
    n_bs, t_bs = _score(g_base)
    body = (f"committed in c6e18a3, before the run\n\n"
            f"baseline  {n_bs} of {t_bs} cells pass\n"
            f"adaptive  {n_up} of {t_up} cells pass\n\n"
            f"The gate is only half the rule. A detector\n"
            f"that flattens the systematic by detecting\n"
            f"less passes the gate and fails recovery;\n"
            f"figure h07 and the report give both.\n\n"
            f"The threshold FORM is published\n"
            f"(arXiv:2609.00225 IV.1, k=3 for 304 A);\n"
            f"k=2.5 and 3.5 bracket it here. It is not\n"
            f"Hamada et al. 2024, which states no k.")
    ax.text(0.0, 0.76, body, fontsize=8, color=p["text_secondary"], va="top")
    ax.text(0.0, 0.06, verdict, fontsize=13, color=col, weight="bold")

    caption(fig, "h06 -- the gate applied to both detectors through the same "
                 "unchanged criterion. The two ladders are drawn on separate "
                 "axes because they are not the same ladder: a baseline rung "
                 "is a multiple of the frame's band median, an upgrade cell "
                 "is mu + k sigma of that band. Only the dashed line is "
                 "shared, and only it is the comparison.", mode)
    return fig


def sigma_drift_figure(st, mode="light"):
    """h07 -- sigma_field against time, the drift a width-based rule imports.

    Chatzistergos' warning in concrete form: a threshold built on a width
    inherits whatever that width does over a solar cycle. The panel beside it
    is the quiet-Sun level on the same time axis, so the reader can see
    whether the two drift together or apart.
    """
    p = palette(mode)
    t = pd.to_datetime(st["t_obs"], utc=True)
    yr = (t - t.min()).dt.total_seconds() / (365.25 * 86400.0)
    fig, axes = plt.subplots(3, 1, figsize=(12.4, 7.6), sharex=True)

    for ax, col, lab, c in (
            (axes[0], "sigma_field", r"$\sigma_{field}$ (conditioned)", 0),
            (axes[1], "mu_field", r"$\mu_{field}$ (conditioned)", 1),
            (axes[2], "quiet_sun", "quiet Sun (DN/s), for scale", 2)):
        v = st[col].to_numpy(dtype=float)
        ax.plot(t, v, lw=0.5, alpha=0.45, color=p["categorical"][c])
        k = 55
        if len(v) > k:
            sm = pd.Series(v).rolling(k, center=True, min_periods=k // 3).median()
            ax.plot(t, sm, lw=2.0, color=p["categorical"][c])
        sl = np.polyfit(yr, v, 1)[0]
        ax.plot(t, np.polyval(np.polyfit(yr, v, 1), yr), ls="--", lw=1.3,
                color=p["text_primary"])
        ax.set_ylabel(lab)
        ax.text(0.005, 0.90, f"linear trend {sl:+.4g} per year "
                             f"({sl * float(yr.max()) / float(np.mean(v)) * 100:+.1f}% "
                             f"over the window)",
                transform=ax.transAxes, fontsize=8, color=p["text_primary"])

    if "sigma_clipped" in st.columns:
        axes[0].plot(t, st["sigma_clipped"].to_numpy(dtype=float), lw=0.5,
                     alpha=0.5, color=p["categorical"][3])
        axes[0].text(0.005, 0.74, "lower trace: the published iterative "
                                  "sigma-clip (diagnostic; the pre-registered "
                                  "statistic is the plain one)",
                     transform=axes[0].transAxes, fontsize=7.5,
                     color=p["categorical"][3])
    axes[0].set_title("A sigma-based threshold inherits whatever sigma does",
                      loc="left", fontsize=9)
    axes[-1].set_xlabel("date")
    caption(fig, "h07 -- sigma_field per frame over the science window, with "
                 "mu_field and the quiet-Sun level beneath it on the same "
                 "axis. Plotted because the upgrade's threshold is built on a "
                 "width: whatever trend sigma carries, the threshold carries "
                 "too. Trends are a straight-line fit over the window, not a "
                 "cycle model.", mode)
    return fig


# --------------------------------------------------------------------- all
def all_figures(frame, quiet, cat, strip, wedges, summ_mu, summ_dist,
                cells, out_dir, upgrade=None, completeness=None):
    """Render whatever W4 products exist, light and dark."""
    from .style import save_both_modes
    made = []
    if frame is not None:
        made += save_both_modes(
            lambda m: detected_frame_figure(
                frame["contrast"], frame["labels"], frame["t_obs"],
                frame["level"], mode=m),
            out_dir, "h01_detected_frame")
    if cat is not None and quiet is not None and len(quiet):
        made += save_both_modes(lambda m: counts_in_time_figure(cat, quiet, m),
                                out_dir, "h02_counts_in_time")
    if cat is not None:
        made += save_both_modes(lambda m: area_distribution_figure(cat, m),
                                out_dir, "h03_area_distribution")
    if cat is not None and strip is not None:
        made += save_both_modes(
            lambda m: wrap_figure(cat, strip["lon"], strip["lat"],
                                  strip["joined"], strip["split"], m),
            out_dir, "h04_wrap")
    if wedges:
        made += save_both_modes(lambda m: wedge_figure(wedges, m),
                                out_dir, "h05_one_observer_wedges")
    if summ_mu is not None:
        made += save_both_modes(
            lambda m: kmas_recall_figure(summ_mu, summ_dist, cells, m),
            out_dir, "h08_kmas_recall")
    if upgrade is not None:
        made += save_both_modes(
            lambda m: upgrade_gate_figure(
                upgrade["gate_up"], upgrade["gate_base"],
                upgrade["gate_max_sigma"], upgrade["promoted"], m),
            out_dir, "h06_upgrade_gate")
        made += save_both_modes(
            lambda m: sigma_drift_figure(upgrade["stats"], m),
            out_dir, "h07_sigma_drift")
    if completeness is not None:
        made += save_both_modes(
            lambda m: completeness_figure(
                completeness["summ_b"], completeness["summ_a"],
                completeness["cells_b"], completeness["cells_a"], m),
            out_dir, "h09_completeness")
    return made
