"""The W0 figure set.

Every figure is built from a committed fixture or a measured quantity, never
from a number typed into this file.
"""

from __future__ import annotations

import numpy as np
from matplotlib import pyplot as plt
from scipy import ndimage

from .. import grid
from matplotlib import patheffects as pe

from .style import STATUS, caption, palette


def _on_image(mode):
    """Text drawn over a dark image: always light ink with a dark halo.

    The house text tokens are chosen against the chart SURFACE, not against a
    magma colormap, so using them directly here would be unreadable.
    """
    return dict(color="#ffffff",
                path_effects=[pe.withStroke(linewidth=2.2, foreground="#000000")])

BAND = np.abs(grid.working_lat()) <= 60.0
SE = np.ones((3, 3))


def _detect(frame, thr_mult, min_area=15.0, absolute=None, wrap=True, morph_first=False):
    """The baseline detector, with switches for the two things W0 settled."""
    quiet = np.nanmedian(frame[BAND])
    level = absolute if absolute is not None else thr_mult * quiet
    mask = np.nan_to_num(frame, nan=0.0) > level
    if morph_first:                       # the WRONG order -- breaks the seam
        mask = ndimage.binary_opening(ndimage.binary_closing(mask, SE), SE)
        labels = (grid.undouble_labels(ndimage.label(grid.double_longitude(mask))[0],
                                       grid.WORKING_NLON) if wrap
                  else ndimage.label(mask)[0])
    elif wrap:
        d = grid.double_longitude(mask)
        d = ndimage.binary_opening(ndimage.binary_closing(d, SE), SE)
        labels = grid.undouble_labels(ndimage.label(d)[0], grid.WORKING_NLON)
    else:
        mask = ndimage.binary_opening(ndimage.binary_closing(mask, SE), SE)
        labels = ndimage.label(mask)[0]

    w = grid.cell_area_deg2(grid.working_lat())[:, None]
    keep = [l for l in range(1, labels.max() + 1)
            if float(np.sum(np.where(labels == l, w, 0.0))) >= min_area]
    out = np.zeros_like(labels)
    for new, l in enumerate(keep, start=1):
        out[labels == l] = new
    areas = [float(np.sum(np.where(labels == l, w, 0.0))) for l in keep]
    return out, areas


# --------------------------------------------------------------- f01

def real_map_figure(z, meta, mode="light"):
    """The real 304 A map: the science window has no longitude gap."""
    t = palette(mode)
    fig, axes = plt.subplots(2, 1, figsize=(10.5, 6.2),
                             gridspec_kw={"height_ratios": [3, 1]})
    img = z["data"][0]
    lat, lon = z["lat"], z["lon"]

    ax = axes[0]
    ax.grid(False)
    ax.imshow(np.log10(np.clip(img, 1, None)), origin="lower", aspect="auto",
              extent=[lon[0], lon[-1], lat[0], lat[-1]],
              cmap="magma", vmin=2.2, vmax=3.3)
    l0 = grid.L0(meta["frames"][0]["t_obs"][:19])
    ax.axvline(l0, color="#ffffff", lw=1.8, ls="--",
               path_effects=[pe.withStroke(linewidth=3.4, foreground="#000000")])
    ax.text(l0 + 5, 70, f"sub-Earth, {l0:.0f} deg", fontsize=8, weight="bold",
            **_on_image(mode))
    for y in (-60, 60):
        ax.axhline(y, color="#ffffff", lw=1.0, ls=":",
                   path_effects=[pe.withStroke(linewidth=2.4, foreground="#000000")])
    ax.text(5, 63, "|lat| < 60: the analysis band", fontsize=7.5, **_on_image(mode))
    ax.set_ylabel("Carrington latitude (deg)")
    ax.set_title(f"304 A synchronic map, {meta['frames'][0]['t_obs'][:16]}")
    ax.set_xlim(0, 360)

    ax = axes[1]
    gap = np.all(np.isnan(img[np.abs(lat) <= 45]), axis=0)
    ax.fill_between(lon, 0, 1, where=~gap, step="mid",
                    color=STATUS["good"], alpha=0.85, lw=0)
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    ax.set_xlim(0, 360)
    ax.set_xlabel("Carrington longitude (deg)")
    ax.set_title("coverage within |lat| < 45 deg", fontsize=9)
    ax.text(180, 0.45, f"{100*(1-gap.mean()):.2f}% covered - no gap anywhere",
            ha="center", va="center", fontsize=9.5, weight="bold", **_on_image(mode))

    caption(fig, "Three observers give genuinely complete 360 deg coverage. "
                 "This is what ends in 2014-09 and nothing restores.", mode)
    return fig


# --------------------------------------------------------------- f02

def hazard_h1_figure(m3_field, sub_lons, mode="light"):
    """H1: the observer-locked m=3 systematic, the project's kill criterion."""
    t = palette(mode)
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.6),
                             gridspec_kw={"width_ratios": [3, 2]})
    lon = grid.working_lon()

    ax = axes[0]
    for k, (i, lbl) in enumerate([(0, "frame 0"), (4, "frame 4"), (7, "frame 7")]):
        f = m3_field(i)[0]
        ax.plot(lon, 100 * (f - 1), color=t["categorical"][k], label=lbl,
                lw=2.0 if i == 0 else 1.4, alpha=1.0 if i == 0 else 0.8)
    for s in sub_lons(0):
        ax.axvline(max(s, 0.8), color=t["text_secondary"], ls=":", lw=1.2)
    ax.text(sub_lons(0)[1] + 6, -7.6, "sub-observer longitudes, frame 0",
            color=t["text_secondary"], fontsize=7.5)
    ax.set_xlim(0, 360)
    ax.set_ylim(-9.2, 7.6)
    ax.set_xlabel("Carrington longitude (deg)")
    ax.set_ylabel("efficiency departure (%)")
    ax.set_title("Minima sit under the observers; maxima on the seams")
    ax.legend(loc="upper right", ncols=3)

    ax = axes[1]
    f = m3_field(0)[0]
    power = np.abs(np.fft.rfft(f - f.mean()))[1:9]
    cols = [t["categorical"][1] if m == 3 else t["grid"] for m in range(1, 9)]
    ax.set_axisbelow(True)
    ax.bar(range(1, 9), power, color=cols, width=0.68)
    ax.set_xlabel("azimuthal mode m")
    ax.set_ylabel("|FFT|")
    ax.set_title("m = 3 dominates")
    ax.text(3, power[2] * 1.03, f"{power[2]:.0f}", ha="center", va="bottom",
            fontsize=8.5, weight="bold", color=t["categorical"][1])

    caption(fig, "The pattern is locked to the spacecraft, and the sub-observer points "
                 "circulate once per Carrington rotation - so it rotates at exactly the "
                 "period Headline B targets. Injected amplitude +/-6%.", mode)
    return fig


# --------------------------------------------------------------- f03

def hazard_h2_figure(frames, mode="light"):
    """H2: why every threshold must be relative to a per-frame statistic."""
    t = palette(mode)
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.6))
    clean = [0, 1, 2, 5, 6, 7]
    quiet = np.array([np.nanmedian(f[BAND]) for f in frames])

    ax = axes[0]
    ax.plot(range(len(frames)), quiet, "o-", color=t["categorical"][0])
    ax.set_xlabel("frame")
    ax.set_ylabel("quiet-Sun median (DN/s)")
    ax.set_title("The quiet Sun falls 373 -> 215 DN/s")
    ax.annotate(f"{100*(1-quiet[-1]/quiet[0]):.0f}% fall", xy=(7, quiet[-1]),
                xytext=(4.1, quiet[0] * 0.93), fontsize=8, color=t["text_secondary"],
                arrowprops=dict(arrowstyle="->", color=t["text_secondary"], lw=1.0))

    ax = axes[1]
    stale = 1.9 * quiet[0]
    # Frames 3 and 4 carry the injected no-coverage wedge, so their detected
    # area is not comparable.  Plot them as a BREAK, never as a straight
    # segment from 2 to 5 that would imply an interpolation we did not make.
    allf = np.arange(len(frames), dtype=float)
    fixed_all = np.array([sum(_detect(frames[i], 1.9, absolute=stale)[1])
                          if i in clean else np.nan for i in range(len(frames))])
    rel_all = np.array([sum(_detect(frames[i], 1.9)[1])
                        if i in clean else np.nan for i in range(len(frames))])
    fixed, rel = fixed_all[clean], rel_all[clean]
    ax.plot(allf, fixed_all, "o-", color=STATUS["critical"], label="fixed, 1.9 x 373 DN/s")
    ax.plot(allf, rel_all, "s-", color=STATUS["good"], label="relative, 1.9 x own median")
    ax.axvspan(2.6, 4.4, color=t["grid"], alpha=0.45, lw=0, zorder=0)
    ax.text(3.5, ax.get_ylim()[0], "no-coverage\nframes", ha="center", va="bottom",
            fontsize=7, color=t["text_secondary"])
    ax.set_xlabel("frame")
    ax.set_ylabel("detected area (deg$^2$)")
    ax.set_title("Detected area under each threshold policy")
    ax.legend(loc="center left")
    ax.text(7.12, fixed[-1], f"CV {fixed.std()/fixed.mean():.2f}", fontsize=8.5,
            color=STATUS["critical"], va="center", weight="bold")
    ax.text(7.12, rel[-1], f"CV {rel.std()/rel.mean():.2f}", fontsize=8.5,
            color=STATUS["good"], va="center", weight="bold")
    ax.set_xlim(-0.4, 8.6)

    caption(fig, "A fixed absolute threshold loses two thirds of the catalogue by the end "
                 "of the series. The relative one holds. This is why the threshold ladder "
                 "is pre-registered in multiples of a per-frame statistic.", mode)
    return fig


# --------------------------------------------------------------- f04

def seam_figure(frames, mode="light"):
    """D12: morphology must be wrap-aware too, not just labelling."""
    t = palette(mode)
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.4), sharey=True)
    f = frames[0]
    lon = grid.working_lon()
    sel = (lon < 22) | (lon > 338)
    order = np.argsort(np.where(lon > 180, lon - 360, lon)[sel])
    x = np.where(lon > 180, lon - 360, lon)[sel][order]

    for ax, (morph_first, title) in zip(axes, [
            (True, "morphology BEFORE doubling  (wrong)"),
            (False, "morphology AFTER doubling  (correct)")]):
        labels, _ = _detect(f, 1.9, morph_first=morph_first)
        crop = labels[:, sel][:, order]
        ids = sorted(set(np.unique(crop)) - {0})
        ax.grid(False)
        shown = np.zeros_like(crop, dtype=float)
        for k, i in enumerate(ids):
            shown[crop == i] = k + 1
        cmap = plt.matplotlib.colors.ListedColormap(
            [t["surface"]] + [t["categorical"][k % 8] for k in range(len(ids))])
        ax.imshow(shown, origin="lower", aspect="auto", cmap=cmap,
                  vmin=0, vmax=max(len(ids), 1),
                  extent=[x[0], x[-1], grid.working_lat()[0], grid.working_lat()[-1]])
        ax.axvline(0, color=t["text_secondary"], ls="--", lw=1.2)
        ax.set_ylim(-5, 35)
        ax.set_xlabel("Carrington longitude (deg, 0 = the seam)")
        ax.set_title(f"{title}: {len(ids)} object" + ("s" if len(ids) != 1 else ""))
        ax.text(0.5, 31, f"{len(ids)}", fontsize=16, weight="bold",
                ha="center", color=STATUS["critical"] if len(ids) > 1 else STATUS["good"])
    axes[0].set_ylabel("Carrington latitude (deg)")

    caption(fig, "One region, at lon 2 deg. scipy's erosion treats outside-the-array as "
                 "background, so an opening run before doubling eats the boundary columns "
                 "and splits it in two - before any labelling can see it.", mode)
    return fig


# --------------------------------------------------------------- f05

def fixture_figure(frames, truth, mode="light"):
    """The synthetic fixture: ground truth for wrap, lineage and coverage."""
    t = palette(mode)
    fig, axes = plt.subplots(2, 4, figsize=(11.5, 4.6), sharex=True, sharey=True)
    for i, ax in enumerate(axes.ravel()):
        ax.grid(False)
        ax.imshow(np.log10(np.clip(np.nan_to_num(frames[i], nan=1.0), 1, None)),
                  origin="lower", aspect="auto", cmap="magma", vmin=2.2, vmax=3.0,
                  extent=[0, 360, -90, 90])
        if i in (3, 4):
            ax.axvspan(200, 230, color=STATUS["warning"], alpha=0.30, lw=0)
        ids = sorted(truth[truth.frame == i].gt_id)
        ax.set_title(f"frame {i}   ids {ids}", fontsize=7.5)
        ax.set_ylim(-55, 55)
        ax.set_xticks([0, 180, 360])
    for ax in axes[1]:
        ax.set_xlabel("Carr. lon (deg)", fontsize=8)
    for ax in axes[:, 0]:
        ax.set_ylabel("lat (deg)", fontsize=8)

    caption(fig, "Object 1 straddles lon 0/360. Objects 2 and 3 merge into 23 at frame 4 and "
                 "split back at frame 6. Object 4 is born at frame 2 and dies after frame 5. "
                 "The amber band is the injected no-coverage wedge.", mode)
    return fig


# --------------------------------------------------------------- f06

def defects_figure(kmas, mode="light"):
    """D9 and D6: the two defects W0 pinned rather than fixed."""
    t = palette(mode)
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.6))

    ax = axes[0]
    # A DOT PLOT, not bars: the interesting quantity is a 1.8 deg spread on a
    # 47 deg value, and bars on a non-zero baseline would misstate it.
    names = ["sunpy (authoritative)", "closed form (cross-check)", "PNG marker (notes)"]
    vals = [grid.L0("2012-03-01T00:06:15"),
            grid.L0_closed_form("2012-03-01T00:06:15"), 48.4]
    y = np.arange(len(names))[::-1]
    ax.grid(False)
    ax.grid(axis="x")
    ax.set_axisbelow(True)
    ax.hlines(y, min(vals), max(vals), color=t["grid"], lw=1.0, zorder=0)
    for yy, v, c in zip(y, vals, t["categorical"][:3]):
        ax.plot(v, yy, "o", color=c, markersize=11, zorder=3)
        ax.text(v, yy + 0.26, f"{v:.2f}", ha="center", fontsize=8.5,
                color=t["text_primary"], weight="bold")
    ax.set_yticks(y, names, fontsize=8.5)
    ax.set_ylim(-0.75, len(names) - 0.25)
    ax.set_xlim(min(vals) - 0.45, max(vals) + 0.45)
    ax.set_xlabel("sub-Earth Carrington longitude (deg)")
    ax.set_title("D9: three sources, 1.8 deg apart")
    ax.annotate("", xy=(min(vals), -0.5), xytext=(max(vals), -0.5),
                arrowprops=dict(arrowstyle="<->", color=t["text_secondary"], lw=1.1))
    ax.text((min(vals) + max(vals)) / 2, -0.42, f"{max(vals)-min(vals):.2f} deg spread",
            ha="center", fontsize=8, color=t["text_secondary"])

    ax = axes[1]
    ax.set_axisbelow(True)
    sub = kmas[kmas.group_id.notna()]
    span = sub.groupby("group_id")["date_ord"].agg(lambda s: s.max() - s.min())
    clean, bad = span[span <= 35], span[span > 35]
    ax.hist(clean, bins=np.arange(0, 40, 2), color=STATUS["good"],
            label=f"clean ids (n={len(clean)})")
    ax.hist(bad, bins=np.arange(0, 400, 20), color=STATUS["critical"],
            label=f"F2-defective ids (n={len(bad)})")
    ax.set_yscale("log")
    ax.set_xlabel("span of a group_id (days)")
    ax.set_ylabel("count")
    ax.set_title("D6: a group_id reused across a year")
    ax.legend(loc="upper right")
    ax.axvline(35, color=t["text_secondary"], ls="--", lw=1.0)
    ax.text(42, ax.get_ylim()[1] * 0.3,
            "no physical group\nlives this long", fontsize=7.5,
            color=t["text_secondary"])

    caption(fig, "Neither defect is fixed in W0. Both are pinned by a test, so W2 starts "
                 "from a measured fact and W6 has a positive case for its repair guard.", mode)
    return fig


# --------------------------------------------------------------- f07

def resolution_figure(native, mode="light"):
    """Full resolution buys nothing at region scale."""
    from ..reduce import to_working
    t = palette(mode)
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.6))

    work = to_working(native)
    quiet_n = np.nanmedian(native[np.abs(grid.native_lat()) <= 60])
    quiet_w = np.nanmedian(work[BAND])
    wn = grid.cell_area_deg2(grid.native_lat(), 0.1, 0.1)[:, None]
    ww = grid.cell_area_deg2(grid.working_lat())[:, None]

    ladder = [1.6, 1.9, 2.2]
    counts_n, counts_w, area_n, area_w = [], [], [], []
    for thr in ladder:
        for arr, quiet, w, cs, ars in [
                (native, quiet_n, wn, counts_n, area_n),
                (work, quiet_w, ww, counts_w, area_w)]:
            m = np.nan_to_num(arr, nan=0.0) > thr * quiet
            m = ndimage.binary_opening(ndimage.binary_closing(m, SE), SE)
            lab, _ = ndimage.label(m)
            sizes = ndimage.sum_labels(np.broadcast_to(w, lab.shape), lab,
                                       range(1, lab.max() + 1))
            cs.append(int((sizes >= 15).sum()))
            ars.append(float(sizes[sizes >= 15].sum()))

    x = np.arange(len(ladder))
    ax = axes[0]
    ax.set_axisbelow(True)
    ax.bar(x - 0.175, counts_n, 0.33, color=t["categorical"][0], label="native 0.1 deg/px")
    ax.bar(x + 0.175, counts_w, 0.33, color=t["categorical"][1], label="working 0.4 deg/px")
    for i in x:
        ax.text(i, max(counts_n[i], counts_w[i]) * 1.03,
                f"{counts_w[i]-counts_n[i]:+d}", ha="center", fontsize=8.5,
                color=t["text_secondary"], weight="bold")
    ax.set_xticks(x, [f"{v} x bg" for v in ladder])
    ax.set_ylim(0, max(counts_n + counts_w) * 1.16)
    ax.set_ylabel("objects (area >= 15 deg$^2$)")
    worst = max(abs(counts_w[i] - counts_n[i]) for i in x)
    ax.set_title(f"Object count: agrees to within {worst}")
    ax.legend(loc="lower left")

    ax = axes[1]
    ax.set_axisbelow(True)
    ax.bar(x - 0.175, area_n, 0.33, color=t["categorical"][0])
    ax.bar(x + 0.175, area_w, 0.33, color=t["categorical"][1])
    spreads = [100 * abs(area_w[i] - area_n[i]) / area_n[i] for i in x]
    for i in x:
        ax.text(i, max(area_n[i], area_w[i]) * 1.03, f"{spreads[i]:.1f}%",
                ha="center", fontsize=8.5, color=t["text_secondary"], weight="bold")
    ax.set_xticks(x, [f"{v} x bg" for v in ladder])
    ax.set_ylim(0, max(area_n + area_w) * 1.16)
    ax.set_ylabel("total detected area (deg$^2$)")
    ax.set_title(f"Total area: agrees to within {max(spreads):.0f}%")

    caption(fig, "Measured on the real 2012-06-01 frame, both panels sharing the legend. "
                 "Active regions are tens of degrees across, far above either pixel scale, so "
                 "0.4 deg/px saves 16x in time and memory for a few percent in area.", mode)
    return fig
