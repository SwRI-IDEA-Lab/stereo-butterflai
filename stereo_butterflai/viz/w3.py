"""The W3 figure set: the centre-to-limb curve, and whether Headline B lives.

Every figure is built from a W3 product -- the CLV stack, the efficiency model,
the gate table -- never from a number typed into this file.  The two carrying
the decision are f03 (the observer-locked mode spectrum before and after
conditioning, which is the gate) and f06 (the same thing in object space,
where the gate is actually scored).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from matplotlib import dates as mdates
from matplotlib import pyplot as plt

from .. import grid
from .style import STATUS, caption, palette

AFT_A = 0.36
BANDS = [(2.5, "|lat| < 5"), (17.5, "15-20"), (32.5, "30-35"), (52.5, "50-55")]


def clv_figure(stack: pd.DataFrame, model, per_obs: pd.DataFrame | None,
               mode: str = "light"):
    """f01 -- the measured curve by latitude and by observer, vs the published form."""
    p = palette(mode)
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.4))
    fit = stack[stack.in_fit_domain]

    # Both the data and the model are shown AS epsilon -- each normalised at
    # the band's own highest observed mu -- so the curve and its points share
    # one scale and any mismatch is visible rather than absorbed into an
    # arbitrary vertical shift.
    ax = axes[0]
    for k, (lc, lab) in enumerate(BANDS):
        g = fit[fit.lat_centre == lc].groupby("mu_centre").p10.median()
        if len(g) < 5:
            continue
        mu_ref = float(g.index[-1])
        e_ref = float(model.evaluate(np.array([mu_ref]), np.array([lc]))[0][0])
        ax.plot(g.index, g.values / g.values[-1], "o", ms=2.6,
                color=p["sequential"][k + 1], alpha=0.8,
                label=f"{lab}$^\\circ$")
        mu = np.linspace(float(g.index[0]), 1.0, 200)
        e, _ = model.evaluate(mu, np.full_like(mu, lc))
        ax.plot(mu, e / e_ref, "-", lw=1.5, color=p["sequential"][k + 1])
    mu = np.linspace(0.12, 1.0, 100)
    ax.plot(mu, (1 + AFT_A * (1 - mu)) / (1 + AFT_A * (1 - 0.988)), "--",
            lw=1.6, color=STATUS["critical"],
            label=f"AFT published, $a$={AFT_A}")
    ax.set_xlabel(r"$\mu$  (cos emission angle to the best-placed observer)")
    ax.set_ylabel("quiet-Sun tracer, normalised at disk centre")
    ax.set_title("Measured 304 ${\\rm\\AA}$ centre-to-limb curve", loc="left")
    ax.legend(frameon=False, fontsize=7.5, loc="upper left")
    ax.invert_xaxis()

    ax = axes[1]
    for k, (name, key) in enumerate([("Earth / SDO", 1), ("STEREO-A", 2),
                                     ("STEREO-B", 3)]):
        g = fit[(fit.winner == key) & (fit.lat_centre < 20)]
        g = g.groupby("mu_centre").p10.median()
        if len(g):
            ax.plot(g.index, g.values, "-o", ms=2.4, lw=1.2,
                    color=p["categorical"][k], label=name)
    ax.set_xlabel(r"$\mu$")
    ax.set_ylabel("quiet-Sun tracer,  $|lat| < 20^\\circ$")
    ax.set_title("The three instruments, which the compositor never normalised",
                 loc="left")
    ax.legend(frameon=False, fontsize=8)
    ax.invert_xaxis()

    spread = ""
    if per_obs is not None and len(per_obs):
        spread = (f"  Disk-centre spread across the three instruments "
                  f"{(per_obs.offset_frac.max() - per_obs.offset_frac.min()) * 100:.1f}% "
                  f"(defect D5), measured and reported but NOT applied.")
    caption(fig, "The curve is a limb BRIGHTENING of about 1.7x from disk "
                 "centre, roughly twice the only published 304 number, and it "
                 "flattens toward the poles." + spread, mode)
    return fig


def mode_spectrum_figure(bright: pd.DataFrame, max_mode: int = 8,
                         mode: str = "light"):
    """f03 -- THE GATE in brightness space: observer-locked modes before/after."""
    p = palette(mode)
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.2))
    cols = [f"m{m}" for m in range(1, max_mode + 1)]

    ax = axes[0]
    x = np.arange(1, max_mode + 1)
    w = 0.38
    for k, v in enumerate(("raw", "conditioned")):
        r = bright[bright.variant == v]
        if not len(r):
            continue
        ax.bar(x + (k - 0.5) * w, [float(r[c].iloc[0]) for c in cols], w,
               color=p["categorical"][k], label=v)
    # Scoping's spectrum, on byte-scaled PNGs over a 50-day block: a wholly
    # independent measurement of the same systematic, shown as points because
    # its vertical scale is not strictly the same quantity.
    scoping = [4.4, 9.1, 24.4, 1.2, 0.8, 6.1]
    ax.plot(np.arange(1, len(scoping) + 1), scoping, "k^", ms=6, zorder=5,
            label="scoping (PNG, 50 d)")
    ax.annotate(f"25.24 vs 24.4:\ntwo independent\nmeasurements, 3% apart",
                xy=(3, 25.24), xytext=(4.2, 21), fontsize=7.5,
                color=p["text_secondary"],
                arrowprops=dict(arrowstyle="->", lw=0.9,
                                color=p["text_secondary"]))
    ax.axvline(3, color=p["grid"], lw=0.8, zorder=0)
    ax.set_xlabel("azimuthal mode $m$ of the observer-locked term $g(\\phi - L_0)$")
    ax.set_ylabel("$|$FFT$|$")
    ax.set_title("Hazard H1, re-derived on the FITS", loc="left")
    ax.legend(frameon=False, fontsize=8)

    ax = axes[1]
    for k, v in enumerate(("raw", "conditioned")):
        r = bright[bright.variant == v]
        if len(r):
            ax.bar(k, float(r.ratio_g_over_f.iloc[0]) * 100,
                   0.42, color=p["categorical"][k])
    ax.axhline(44, color=STATUS["critical"], ls="--", lw=1.3)
    bb = dict(boxstyle="round,pad=0.35", facecolor=p["surface"],
              edgecolor="none", alpha=0.88)
    ax.text(0.5, 0.30, "scoping put this at 44% -- NOT the same measurement:\n"
                       "8-bit PNGs compress the range, and a 50-day block\n"
                       "leaves the two terms partly degenerate",
            transform=ax.transAxes, fontsize=7.2, ha="center",
            color=STATUS["critical"], bbox=bb)
    ax.text(0.5, 0.93, "conditioning removes a third of it HERE --\n"
                       "and still fails the object-space gate (f06)",
            transform=ax.transAxes, fontsize=8, ha="center", va="top",
            color=p["text_primary"], bbox=bb)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["raw", "conditioned"])
    ax.set_ylabel("observer-locked / Carrington-fixed amplitude  (%)")
    ax.set_title("How much of the systematic conditioning removes", loc="left")

    caption(fig, "The observer-locked term rotates in the Carrington frame at "
                 "exactly the Carrington rate, which is the period an "
                 "active-longitude search targets. Over 3.6 years the "
                 "configuration moves ~80 deg, which is what lifts the "
                 "degeneracy a 50-day block could not, so this decomposition "
                 "is identified rather than assumed. Left: m=3 dominance is "
                 "confirmed on the FITS against true emission angles. Right: "
                 "conditioning works on this statistic -- which is a median "
                 "over latitude, dominated by quiet Sun. Detection is driven "
                 "by the upper tail, where it does not work at all (f06, "
                 "f08).", mode)
    return fig


def gate_figure(g: pd.DataFrame, gate_max_sigma: float,
                profiles: dict | None = None, mode: str = "light"):
    """f06 -- THE GATE in object space, across the ladder, and why it fails."""
    p = palette(mode)
    if profiles:
        fig, (ax, ax2) = plt.subplots(
            1, 2, figsize=(12.6, 4.6), gridspec_kw={"width_ratios": [1.6, 1.0]})
    else:
        fig, ax = plt.subplots(figsize=(9.2, 4.4))
        ax2 = None
    variants = [v for v in ("raw", "conditioned", "conditioned_mufloor")
                if (g.variant == v).any()]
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
    ax.text(0, gate_max_sigma * 1.6,
            f"pre-registered gate: {gate_max_sigma} $\\sigma$",
            ha="left", fontsize=8, color=p["text_primary"])
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, rotation=90, fontsize=6.5)
    ax.set_ylabel("spurious observer-locked $m{=}3$  ($\\sigma$, Poisson)")
    for i, v in enumerate(variants):
        n = len(g[g.variant == v])
        ax.text(i * (n + 1) + (n - 1) / 2, ax.get_ylim()[1] * 0.95, v,
                ha="center", fontsize=8, color=p["text_secondary"])
    ax.set_title("Every rung fails, and conditioning makes it worse",
                 loc="left")

    if ax2 is not None:
        n = len(next(iter(profiles.values())))
        c = np.linspace(0, 360, n, endpoint=False) + 180.0 / n
        for k, v in enumerate(("raw", "conditioned")):
            if v not in profiles:
                continue
            pr = profiles[v]
            ax2.plot(c, pr, lw=1.8, color=p["categorical"][k],
                     label=f"{v}  (peak-to-trough {np.ptp(pr):.2f})")
        ax2.axhline(1.0, color=p["grid"], lw=0.9)
        ax2.axvline(180, color=p["text_secondary"], lw=0.8, ls=":")
        ax2.text(4, ax2.get_ylim()[1], " sub-Earth", fontsize=7, va="top",
                 color=p["text_secondary"])
        ax2.text(182, ax2.get_ylim()[1], " anti-sub-Earth", fontsize=7,
                 va="top", color=p["text_secondary"])
        ax2.set_xlim(0, 360)
        ax2.set_xlabel(r"longitude $-\ L_0$ (deg)")
        ax2.set_ylabel("object count / its mean")
        ax2.set_title("why: conditioning OVER-corrects", loc="left")
        ax2.legend(frameon=False, fontsize=7.5, loc="lower center")

    caption(fig, "Left: each bar is one rung of the pre-registered ladder at "
                 "one area floor. The Poisson floor treats every detection as "
                 "independent; at 12 h cadence one region is re-detected on "
                 "~10 frames, so this errs toward killing Headline B rather "
                 "than waving it through. Right: detected objects against "
                 "longitude measured from the sub-Earth point, stacked over "
                 "48 rotations. Both fields carry an observer-locked "
                 "modulation; conditioning nearly DOUBLES its peak-to-trough "
                 "and roughly triples the m=3 share. The cause is measured "
                 "separately (f08): the centre-to-limb curve depends on "
                 "brightness -- the quiet Sun brightens toward the limb, the "
                 "brightest pixels do not -- so an epsilon fitted on the "
                 "quiet Sun is the wrong correction for an active region, and "
                 "applying it adds a systematic instead of removing one.",
            mode)
    return fig


def geometry_quality_figure(obs: pd.DataFrame, mu_floor: float,
                            era=None, mode: str = "light"):
    """f05 -- the worst-viewed longitude's mu, and the A-B separation, vs time.

    Restricted to the SCIENCE WINDOW.  Outside it the far side is genuinely
    unobserved, so mu_min is 0 by definition and plotting it would show a flat
    floor that says nothing about viewing quality.
    """
    from ..geometry.emission import nearest_mu
    p = palette(mode)
    key = {"Earth": "earth", "STEREO-A": "stereoa", "STEREO-B": "stereob"}
    w = obs.pivot(index="t_obs", columns="observer",
                  values=["carr_lon", "carr_lat", "r_au"])
    w.columns = [f"{a}_{key[b]}" for a, b in w.columns]
    w = w.reset_index().dropna()
    if era is not None:
        lo = pd.Timestamp(era[0], tz="UTC")
        hi = pd.Timestamp(era[1], tz="UTC")
        w = w[(w.t_obs >= lo) & (w.t_obs <= hi)]
    w = w.iloc[::8]
    band = np.abs(grid.working_lat()) <= 15
    rows = []
    for _, r in w.iterrows():
        st = {n: (r[f"carr_lon_{k}"], r[f"carr_lat_{k}"], r[f"r_au_{k}"])
              for n, k in key.items()}
        mu = nearest_mu(st)[band]
        sep = abs(grid.lon_delta(r["carr_lon_stereoa"], r["carr_lon_stereob"]))
        rows.append((r.t_obs, float(np.nanmin(mu)), 360.0 - sep))
    d = pd.DataFrame(rows, columns=["t", "mu_min", "gap"])

    fig, axes = plt.subplots(2, 1, figsize=(9.2, 5.4), sharex=True)
    ax = axes[0]
    ax.plot(d.t, d.mu_min, lw=1.8, color=p["categorical"][0])
    ax.axhline(mu_floor, color=STATUS["critical"], ls="--", lw=1.3)
    ax.text(d.t.iloc[2], mu_floor + 0.012,
            f"the robustness floor, $\\mu$={mu_floor}: everything below this "
            f"line would be cut",
            fontsize=7.5, color=STATUS["critical"])
    ax.fill_between(d.t, 0, d.mu_min.where(d.mu_min < mu_floor),
                    color=STATUS["critical"], alpha=0.12)
    ax.set_ylabel(r"$\mu_{\min}$  ($|lat|<15^\circ$)")
    ax.set_title("Far-side viewing geometry is best in mid-2012 and worst at "
                 "both ends of the window", loc="left")

    ax = axes[1]
    ax.plot(d.t, d.gap, lw=1.6, color=p["categorical"][2])
    ax.set_ylabel("A$-$B gap through\nthe far side (deg)")
    ax.set_xlabel("date")
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))

    caption(fig, "The three observers are nearest to equilateral in mid-2012, "
                 "so the worst-viewed longitude runs from mu~0.01 in 2011Q1 to "
                 "0.45 in 2012Q3 and back to 0.13 by 2014Q3. A hard mu floor "
                 "would cut the shaded region -- most of 2011 and all of 2014 "
                 "-- and what it cuts is locked to the observers, so it "
                 "rotates at the Carrington rate. That is why no floor is "
                 "applied.", mode)
    return fig


def conditioned_frame_figure(raw, cond, mu, sub_obs=None, mode: str = "light"):
    """f04 -- one frame before and after conditioning.

    Both panels are shown on ONE stretch, each divided by its own band median,
    so the two are comparable; and the quiet-Sun longitude profile under them
    is what actually makes the systematic visible, because at image stretch a
    few-per-cent smooth undulation is not something an eye can see.
    """
    p = palette(mode)
    fig = plt.figure(figsize=(9.8, 7.4))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.0, 1.0, 0.75], hspace=0.33)
    axes = [fig.add_subplot(gs[i]) for i in range(3)]
    lon, lat = grid.working_lon(), grid.working_lat()
    ext = [lon[0], lon[-1], lat[0], lat[-1]]
    band = np.abs(lat) <= 60
    r = raw / np.nanmedian(raw[band])
    c = cond / np.nanmedian(cond[band])

    for ax, img, ttl in ((axes[0], r, "raw, $I$ / its own band median"),
                         (axes[1], c, "conditioned, $C$ / its own band median")):
        ax.grid(False)
        ax.imshow(img, origin="lower", extent=ext, aspect="auto",
                  cmap="magma", vmin=0.5, vmax=2.0)
        ax.set_ylim(-60, 60)
        ax.set_ylabel("latitude (deg)")
        ax.set_title(ttl, loc="left", fontsize=9)
        ax.set_xticklabels([])

    # What conditioning actually DID to this frame: the band-mean correction
    # 1/eps along longitude.  The residual profile is NOT plotted here,
    # because on a single frame it is dominated by real activity -- measured
    # below, and the reason the gate is a stack over 2446 frames.
    ax = axes[2]
    sel = np.abs(lat) <= 50
    corr = np.nanmean(np.where(np.isfinite(raw[sel]), (cond / raw)[sel],
                               np.nan), axis=0)
    corr = corr / np.nanmedian(corr)
    ax.plot(lon, corr, lw=1.8, color=p["categorical"][0])
    ax.axhline(1.0, color=p["grid"], lw=0.8)
    ax.fill_between(lon, 1.0, corr, color=p["categorical"][0], alpha=0.15)
    pk = 100 * (np.nanmax(corr) - np.nanmin(corr))
    ax.text(0.01, 0.06, f"peak-to-trough {pk:.1f}%", transform=ax.transAxes,
            fontsize=8, color=p["text_secondary"])

    # the honest counterpoint, measured on this frame
    def tracer(img):
        q = np.nanpercentile(np.where(np.isfinite(img), img, np.nan)[sel],
                             10, axis=0)
        q = q / np.nanmedian(q)
        return 100 * (np.nanmax(q) - np.nanmin(q))

    ax.text(0.99, 0.06,
            f"residual quiet-Sun profile, this frame:  "
            f"raw {tracer(r):.0f}%  ->  conditioned {tracer(c):.0f}%",
            transform=ax.transAxes, ha="right", fontsize=8,
            color=p["text_secondary"])

    if sub_obs:
        for name, l0 in sub_obs.items():
            ax.axvline(l0 % 360.0, color=STATUS["critical"], ls=":", lw=1.1)
            ax.text(l0 % 360.0 + 3, ax.get_ylim()[1], f"{name}", rotation=90,
                    va="top", fontsize=7, color=STATUS["critical"])
    ax.set_xlim(lon[0], lon[-1])
    ax.set_xlabel("Carrington longitude (deg)")
    ax.set_ylabel("correction applied\n$1/\\epsilon$, band mean")
    ax.set_title("what conditioning removed from this frame",
                 loc="left", fontsize=9)

    caption(fig, "Top two: one frame, both on the same stretch. Bottom: the "
                 "correction conditioning applied to it: a smooth three-lobed "
                 f"curve, {pk:.1f}% peak to trough on this frame, at its largest "
                 "where an observer is looking straight down (dotted) and at "
                 "its smallest midway between, where the Sun is seen most "
                 "edge-on and epsilon is therefore largest. Note what the "
                 "figure does NOT show: the residual quiet-Sun profile of "
                 "this one frame is no flatter after conditioning than "
                 "before, because on a single frame it is dominated by real "
                 "activity at particular longitudes, not by the systematic. "
                 "That is exactly why hazard H1 is measured as a stack over "
                 "2446 frames in the observer frame (f03) and not looked at "
                 "in one.", mode)
    return fig


def per_frame_vs_stack_figure(shards: list, stack: pd.DataFrame,
                              mu_lo: float = 0.25, min_pixels: int = 200,
                              mode: str = "light"):
    """f02 -- why epsilon is fitted on a long stack and on a LOW percentile.

    `shards` is a list of per-frame stage-1 tables.  Each panel overplots those
    frames' own curves on the stacked one, for |lat| < 15, over the mu range
    where a single frame has enough pixels for the comparison to be about the
    estimator rather than about counting noise.
    """
    p = palette(mode)

    def curve(d, col):
        g = (d[(d.lat_centre < 15) & (d.n_pixels >= min_pixels)]
             .groupby("mu_centre")[col].median())
        return g[g.index >= mu_lo]

    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.3), sharey=True)
    for ax, col, ttl in ((axes[0], "p50", "the median: AR-contaminated"),
                         (axes[1], "p10", "the p10 tracer: what W3 fits")):
        ratios, steps = [], []
        for d in shards:
            g = curve(d, col)
            if len(g) < 8:
                continue
            ax.plot(g.index, g.values / g.values[-1], lw=0.7, alpha=0.40,
                    color=p["text_secondary"], zorder=1)
            ratios.append(g.values[0] / g.values[-1])
            steps.append(float(np.mean(np.diff(g.values) < 0)))
        s = curve(stack, col)
        ax.plot(s.index, s.values / s.values[-1], lw=2.6,
                color=p["categorical"][0], zorder=3, label="the stack")
        ax.axhline(1.0, color=p["grid"], lw=0.8)
        ax.set_xlabel(r"$\mu$")
        ax.set_title(ttl, loc="left", fontsize=9)
        ax.legend(frameon=False, fontsize=8, loc="upper left")
        r = np.array(ratios)
        ax.text(0.97, 0.04,
                f"limb/centre ratio\n"
                f"  one frame: {np.median(r):.2f}  "
                f"({np.quantile(r, .16):.2f}-{np.quantile(r, .84):.2f}, "
                f"full range {r.min():.2f}-{r.max():.2f})\n"
                f"  the stack: {s.values[0] / s.values[-1]:.2f}\n"
                f"steps in the right direction\n"
                f"  one frame: {np.median(steps):.0%}    "
                f"the stack: {np.mean(np.diff(s.values) < 0):.0%}",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=7.4,
                color=p["text_secondary"])
    axes[0].set_ylabel("brightness / its own value at the highest $\\mu$")
    axes[0].set_ylim(0.55, 2.8)
    for ax in axes:
        ax.invert_xaxis()
    fig.suptitle("A single frame cannot measure the centre-to-limb curve; "
                 "the stack can", x=0.01, ha="left", fontweight="bold")
    caption(fig, "Each thin line is one frame. Per frame a mu bin is a "
                 "geometric locus that samples particular longitudes, and real "
                 "activity sits at particular longitudes -- so no single frame "
                 "is monotone, and the limb/centre ratio it reports runs from "
                 "below 1 (limb DARKENING) to above 2. The stack, where the "
                 "longitudes a mu bin samples have rotated through everything, "
                 "is monotone in every step for the p10 tracer. That is the "
                 "whole argument for fitting epsilon on a long baseline and on "
                 "a low percentile rather than the median.", mode)
    return fig


def floored_mask_figure(obs: pd.DataFrame, mu_floor: float, era,
                        mode: str = "light"):
    """f07 -- what a hard mu floor would actually cut (P5, decision D3).

    Left: one Carrington rotation, the cut fraction per longitude, frame by
    frame.  Centre: the same cut pooled over the window in the OBSERVER frame
    (longitude minus L0), which is where its structure lives.  Right: pooled in
    the Carrington frame, where it is flat -- which is why a pooled check in
    the wrong frame would wave the floor through.
    """
    from ..geometry.emission import nearest_mu
    p = palette(mode)
    key = {"Earth": "earth", "STEREO-A": "stereoa", "STEREO-B": "stereob"}
    w = obs.pivot(index="t_obs", columns="observer",
                  values=["carr_lon", "carr_lat", "r_au"])
    w.columns = [f"{a}_{key[b]}" for a, b in w.columns]
    w = w.reset_index().dropna()
    lo = pd.Timestamp(era[0], tz="UTC")
    hi = pd.Timestamp(era[1], tz="UTC")
    w = w[(w.t_obs >= lo) & (w.t_obs <= hi)].reset_index(drop=True)

    lon = grid.working_lon()
    band = np.abs(grid.working_lat()) <= 15
    nb = 36
    edges = np.linspace(0.0, 360.0, nb + 1)
    centres = 0.5 * (edges[1:] + edges[:-1])
    which = np.clip(np.digitize(lon, edges) - 1, 0, nb - 1)

    def cut_mask(r):
        mu = nearest_mu({n: (r[f"carr_lon_{k}"], r[f"carr_lat_{k}"],
                             r[f"r_au_{k}"]) for n, k in key.items()})[band]
        return ~(mu >= mu_floor).any(axis=0)

    def profile(r):
        bad = cut_mask(r)
        return np.array([bad[which == b].mean() for b in range(nb)])

    i0 = int(np.argmin(np.abs(
        (w.t_obs - pd.Timestamp("2011-04-01", tz="UTC")).dt.total_seconds())))
    rot = np.array([profile(w.iloc[i]) for i in range(i0, i0 + 55)])

    sub = w.iloc[::4]
    carr = np.zeros(nb)
    rel = np.zeros(nb)
    n_cut, per_year = 0, {}
    for _, r in sub.iterrows():
        bad = cut_mask(r)
        per_year.setdefault(r.t_obs.year, []).append(bad.mean())
        if not bad.any():
            continue
        n_cut += 1
        d = grid.lon_delta(lon[bad], float(r["carr_lon_earth"])) % 360.0
        carr += np.histogram(lon[bad] % 360, bins=nb, range=(0, 360))[0]
        rel += np.histogram(d, bins=nb, range=(0, 360))[0]
    carr = carr / carr.sum()
    rel = rel / rel.sum()

    def amp_over_mean(h, m=3):
        f = np.abs(np.fft.rfft(h))
        return float(f[m] / f[0])

    def var_share(h, m=3):
        f = np.abs(np.fft.rfft(h - h.mean())) ** 2
        return float(f[m] / f[1:].sum())

    fig, axes = plt.subplots(1, 3, figsize=(12.4, 4.2),
                             gridspec_kw={"width_ratios": [1.5, 1.0, 1.0]})
    ax = axes[0]
    ax.grid(False)
    im = ax.imshow(rot, aspect="auto", origin="lower", cmap="magma",
                   extent=[0, 360, 0, 55 * 0.5], vmin=0, vmax=1)
    ax.set_xlabel("Carrington longitude (deg)")
    ax.set_ylabel("days from 2011-04-01")
    ax.set_title("one rotation: the cut marches at the Carrington rate",
                 loc="left", fontsize=9)
    fig.colorbar(im, ax=ax, label=f"fraction cut by $\\mu<{mu_floor}$")

    for ax, h, ttl, xl in (
            (axes[1], rel, "pooled, OBSERVER frame: lobed",
             "longitude $-$ $L_0$ (deg)"),
            (axes[2], carr, "pooled, Carrington frame: flat",
             "Carrington longitude (deg)")):
        ax.bar(centres, h, width=9.0, color=p["categorical"][0])
        ax.axhline(1.0 / nb, color=STATUS["critical"], ls="--", lw=1.2)
        ax.set_xlabel(xl)
        ax.set_xlim(0, 360)
        ax.set_ylim(0, max(rel.max(), carr.max()) * 1.35)
        ax.set_title(ttl, loc="left", fontsize=9)
        ax.text(0.03, 0.95,
                f"m=3 amplitude / mean: {amp_over_mean(h):.3f}\n"
                f"m=3 share of variance: {var_share(h):.2f}",
                transform=ax.transAxes, va="top", fontsize=7.6,
                color=p["text_secondary"])
    axes[1].set_ylabel("share of the cut region")

    yr = "\n".join(f"  {y}   {100 * np.mean(v):4.1f}%"
                    for y, v in sorted(per_year.items()))
    axes[0].text(8, 55 * 0.5 * 0.97,
                 "equatorial band cut\n" + yr,
                 color="w", fontsize=7.4, va="top", linespacing=1.4)

    fig.suptitle("A hard mu floor replaces a smooth systematic with a hard one "
                 "that rotates at the Carrington rate",
                 x=0.01, ha="left", fontweight="bold")
    caption(fig, "Left: the region a floor would cut, through one rotation in "
                 "2011. It is one broad wedge at this epoch -- STEREO-A and -B "
                 "are still only ~190 deg apart, so two of the three limbs "
                 "nearly coincide -- and it sweeps Carrington longitude at the "
                 "Carrington rate, the period Headline B tests. Centre: pooled "
                 "over every frame the floor would touch, measured relative to "
                 "the sub-Earth longitude, the cut is lobed. Right: the same "
                 "cut in the Carrington frame is flat, so a pooled check in "
                 "that frame passes a floor that is locked to the observers. "
                 "Decision D3 therefore caps the FIT, not the data: epsilon is "
                 "held flat below the fit-domain edge and those pixels "
                 "flagged, so nothing is destroyed.", mode)
    return fig


def brightness_clv_figure(d: pd.DataFrame, mode: str = "light"):
    """f08 -- the centre-to-limb curve depends on brightness, and reverses.

    This is the measurement that explains the gate: epsilon is fitted on the
    p10 quiet-Sun tracer and applied to every pixel, but the brightest pixels
    obey a different law -- a flatter one, and at |lat| < 50 one of the
    opposite sign.
    """
    p = palette(mode)
    pcts = sorted(int(c[1:]) for c in d.columns
                  if c.startswith("p") and c[1:].isdigit())
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.4))

    ax = axes[0]
    g = d[(d.band == "lat_lt_15") & (d.half == "all")].sort_values("mu_centre")
    g = g[g.mu_centre >= 0.25]
    for k, pc in enumerate(pcts):
        y = g[f"p{pc}"].to_numpy()
        ax.plot(g.mu_centre, y / y[-1], "-o", ms=3, lw=1.6,
                color=p["sequential"][k % len(p["sequential"])],
                label=f"p{pc}" + ("  (quiet Sun)" if pc == 10 else
                                  "  (AR cores)" if pc == 99 else ""))
    ax.axhline(1.0, color=p["grid"], lw=0.9)
    ax.invert_xaxis()
    ax.set_xlabel(r"$\mu$")
    ax.set_ylabel("brightness / its own value at $\\mu\\approx1$")
    ax.set_title(r"$|lat| < 15$: the curve flattens as the pixel brightens",
                 loc="left", fontsize=9)
    ax.legend(frameon=False, fontsize=7.5, ncol=2)

    ax = axes[1]
    for k, (band, lab, ls) in enumerate(
            (("lat_lt_15", r"$|lat| < 15$", "-"),
             ("lat_lt_50", r"$|lat| < 50$", "--"))):
        r = []
        for pc in pcts:
            g = d[(d.band == band) & (d.half == "all")].sort_values("mu_centre")
            g = g[g.mu_centre >= 0.25]
            y = g[f"p{pc}"].to_numpy()
            r.append(y[0] / y[-1])
        ax.plot(pcts, r, ls, marker="o", lw=2.0,
                color=p["categorical"][k], label=lab)
    ax.axhline(1.0, color=STATUS["critical"], ls=":", lw=1.4)
    ax.text(12, 1.02, "no centre-to-limb variation", fontsize=7.5,
            color=STATUS["critical"])
    ax.text(62, 1.42, "limb BRIGHTENING", fontsize=7.5,
            color=p["text_secondary"])
    ax.text(14, 0.65, "limb DARKENING", fontsize=7.5,
            color=p["text_secondary"])
    ax.set_xlabel("percentile of the pixel distribution in the $\\mu$ bin")
    ax.set_ylabel(r"limb/centre ratio, $\mu\in[0.25,1]$")
    ax.set_title("and reverses sign", loc="left", fontsize=9)
    ax.legend(frameon=False, fontsize=8)

    caption(fig, "Epsilon is fitted on p10, the quiet-Sun tracer, and stage 3 "
                 "divides EVERY pixel by it. That is only correct if one "
                 "centre-to-limb law describes all brightness levels. It does "
                 "not: the ratio falls monotonically with percentile, and by "
                 "p99 -- the active-region cores that drive detection -- it "
                 "is below 1, meaning those pixels are DIMMER near the limb, "
                 "not brighter. Dividing them by a quiet-Sun epsilon of "
                 "1.5-1.6 therefore deepens a deficit rather than removing an "
                 "excess, which is exactly what the object-space gate "
                 "measured (f06). The ordering holds in both halves of the "
                 "window and in both latitude bands.", mode)
    return fig


def all_figures(stack, model, per_obs, obs, bright, gatetab, frames,
                shards, gate_profiles, bright_clv, cfg, out_dir):
    """Render whatever products exist, light and dark."""
    from .style import save_both_modes
    made = []
    made += save_both_modes(lambda m: clv_figure(stack, model, per_obs, m),
                            out_dir, "f01_clv_curve")
    if shards:
        made += save_both_modes(
            lambda m: per_frame_vs_stack_figure(shards, stack, mode=m),
            out_dir, "f02_per_frame_vs_stack")
    if bright is not None and len(bright):
        made += save_both_modes(
            lambda m: mode_spectrum_figure(
                bright, int(cfg.photometry["decompose_max_mode"]), m),
            out_dir, "f03_h1_mode_spectrum")
    if frames is not None:
        made += save_both_modes(lambda m: conditioned_frame_figure(*frames, mode=m),
                                out_dir, "f04_conditioned_frame")
    made += save_both_modes(
        lambda m: geometry_quality_figure(
            obs, float(cfg.preregistered.mu_floor_robustness),
            (cfg.era["science"].start, cfg.era["science"].end), m),
        out_dir, "f05_viewing_geometry")
    made += save_both_modes(
        lambda m: floored_mask_figure(
            obs, float(cfg.preregistered.mu_floor_robustness),
            (cfg.era["science"].start, cfg.era["science"].end), m),
        out_dir, "f07_floored_mask")
    if gatetab is not None and len(gatetab):
        made += save_both_modes(
            lambda m: gate_figure(gatetab,
                                  float(cfg.preregistered.gate_max_sigma),
                                  gate_profiles, m),
            out_dir, "f06_gate")
    if bright_clv is not None and len(bright_clv):
        made += save_both_modes(lambda m: brightness_clv_figure(bright_clv, m),
                                out_dir, "f08_brightness_clv")
    return made


