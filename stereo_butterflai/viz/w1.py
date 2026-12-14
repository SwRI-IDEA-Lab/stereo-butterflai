"""The W1 figure set: what the harvest and the ingest measured.

Every figure is built from a W1 product -- the frame manifest, the slot table
or the cube itself -- never from a number typed into this file.  The two that
carry new information are f02 (the quiet-Sun drift, measured frame by frame on
the FITS for the first time) and f01 (the observing record, which is what
truncates the science window).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from matplotlib import dates as mdates
from matplotlib import pyplot as plt

from .. import grid
from ..config import load_config
from .style import STATUS, caption, palette

ERA_ORDER = ["ramp_in", "science", "two_observer", "unassigned"]


def _era_bands(ax, mode: str, *, label: bool = True, alpha: float = 0.10,
               y: float = 0.97, va: str = "top") -> None:
    """Shade the configured eras behind the data."""
    cfg = load_config()
    t = palette(mode)
    colours = dict(zip(ERA_ORDER, t["categorical"]))
    for name in ("ramp_in", "science", "two_observer"):
        era = cfg.era[name]
        ax.axvspan(pd.Timestamp(era.start), pd.Timestamp(era.end),
                   color=colours[name], alpha=alpha, lw=0, zorder=0)
        if label:
            ax.annotate(
                name.replace("_", " "),
                xy=(pd.Timestamp(era.start) + (pd.Timestamp(era.end) -
                                               pd.Timestamp(era.start)) / 2, y),
                xycoords=("data", "axes fraction"), ha="center", va=va,
                fontsize=7, color=t["text_secondary"])


def _break_gaps(t: pd.Series, y, max_gap: str = "2D"):
    """Insert a NaN wherever the series skips more than `max_gap`.

    A line drawn straight across the 441-day hole asserts data that does not
    exist.  Every time series in this figure set goes through here.
    """
    t = pd.Series(pd.to_datetime(t)).reset_index(drop=True)
    y = pd.Series(np.asarray(y, dtype=float)).reset_index(drop=True)
    brk = np.flatnonzero(t.diff() > pd.Timedelta(max_gap))
    if not brk.size:
        return t.to_numpy(), y.to_numpy()
    ti = list(t.to_numpy())
    yi = list(y.to_numpy())
    for k in reversed(brk):
        ti.insert(int(k), ti[int(k)] - np.timedelta64(1, "s"))
        yi.insert(int(k), np.nan)
    return np.asarray(ti), np.asarray(yi)


def cadence_figure(slots: pd.DataFrame, gaps: pd.DataFrame, mode: str = "light"):
    """f01 -- the observing record: which 12 h slots exist, and which do not.

    Drawn as a day-by-day strip rather than a bar chart.  Over 2000 days and
    1200 pixels a bar chart collapses into a solid block, which hides the one
    thing the figure is for: the difference between a day with both slots, a
    day with one, and a day with none.
    """
    from matplotlib.colors import BoundaryNorm, ListedColormap
    from matplotlib.patches import Patch

    t = palette(mode)
    fig, (ax_era, ax, ax2) = plt.subplots(
        3, 1, figsize=(10, 5.3), sharex=False,
        gridspec_kw={"height_ratios": [0.24, 0.9, 1.9], "hspace": 0.38})

    s = slots.copy()
    s["day"] = pd.to_datetime(s["slot"]).dt.tz_convert(None).dt.normalize()
    per_day = s.groupby("day")["present"].sum()
    # Every day in the window, zero-filled: a day with no frame must read as
    # zero, not be skipped over.
    days = pd.date_range(per_day.index.min(), per_day.index.max(), freq="D")
    per_day = per_day.reindex(days, fill_value=0).astype(int)

    # -- the era lane, on its own axis so no label can collide with the data
    _era_bands(ax_era, mode, label=True, alpha=0.35)
    ax_era.set_ylim(0, 1)
    ax_era.set_yticks([])
    for side in ("left", "right", "top", "bottom"):
        ax_era.spines[side].set_visible(False)
    ax_era.set_xticks([])
    ax_era.set_title("Every nominal 12-hour slot in the harvest window, "
                     "filled or not", pad=10)

    # -- the coverage strip
    edges = mdates.date2num(days.append(days[-1:] + pd.Timedelta("1D")))
    cmap = ListedColormap([t["grid"], t["categorical"][3],
                           t["categorical"][0]])
    mesh = ax.pcolormesh(edges, [0, 1], per_day.values[None, :],
                         cmap=cmap, norm=BoundaryNorm([-0.5, 0.5, 1.5, 2.5], 3),
                         shading="flat")
    mesh.set_rasterized(True)
    ax.set_yticks([])
    ax.set_ylabel("")
    n2, n1, n0 = [int((per_day == k).sum()) for k in (2, 1, 0)]
    ax.legend(handles=[Patch(facecolor=t["categorical"][0], label=f"both slots ({n2} d)"),
                       Patch(facecolor=t["categorical"][3], label=f"one slot ({n1} d)"),
                       Patch(facecolor=t["grid"], label=f"no frame ({n0} d)")],
              loc="upper center", bbox_to_anchor=(0.5, -0.30), ncol=3,
              frameon=False, fontsize=7.5)

    # -- the hole that ends the science window, labelled inside itself
    big = gaps.iloc[0]
    mid = pd.Timestamp(big["start"]) + (pd.Timestamp(big["end"]) -
                                        pd.Timestamp(big["start"])) / 2
    ax.annotate(f"no FITS at all\n{big['days']:.0f} days",
                xy=(mid, 0.5), xycoords=("data", "axes fraction"),
                ha="center", va="center", fontsize=7.5, fontweight="bold",
                color=STATUS["critical"])
    ax.set_xlim(edges[0], edges[-1])
    ax_era.set_xlim(edges[0], edges[-1])
    ax.xaxis.set_major_locator(mdates.YearLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))

    # -- the longest gaps
    g = gaps.head(10).sort_values("days")
    ax2.barh(range(len(g)), g["days"], color=t["categorical"][1], height=0.68)
    ax2.set_yticks(range(len(g)))
    ax2.set_yticklabels([f"{pd.Timestamp(a).date()}" for a in g["start"]], fontsize=7)
    ax2.set_xscale("log")
    ax2.set_xlabel("gap length (days, log)")
    ax2.set_title(f"The ten longest of {len(gaps)} gaps over a day", fontsize=9)
    ax2.grid(axis="x")
    ax2.set_axisbelow(True)
    for i, v in enumerate(g["days"]):
        ax2.annotate(f"{v:.0f}", xy=(v, i), xytext=(3, 0), textcoords="offset points",
                     va="center", fontsize=7, color=t["text_secondary"])

    caption(fig, "f01 - The FITS series stops at 2014-08-18 and the next frame "
                 f"is {pd.Timestamp(big['end']).date()}: {big['days']:.0f} days "
                 "with no frame at all. That gap, not the Sun, is what "
                 "truncates the science era - the PNG product runs through it.",
            mode)
    return fig


def quiet_sun_figure(man: pd.DataFrame, mode: str = "light"):
    """f02 -- hazard H2, measured frame by frame on the FITS for the first time."""
    cfg = load_config()
    t = palette(mode)
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10, 3.8),
                                  gridspec_kw={"width_ratios": [2.3, 1]})

    tt = pd.to_datetime(man["t_obs"]).dt.tz_convert(None)
    ax.plot(tt, man["quiet_sun"], ".", ms=2.0, color=t["categorical"][0],
            alpha=0.55, label="per frame")
    roll = man.set_index(tt)["quiet_sun"].rolling("27D").median()
    rt, rv = _break_gaps(roll.index, roll.values)
    ax.plot(rt, rv, lw=2.0, color=t["categorical"][1], label="27-day median")
    _era_bands(ax, mode, label=False)
    ax.set_ylabel("quiet-Sun median, DN/s")
    ax.set_title("The threshold reference is not stationary (D4 / hazard H2)")
    ax.legend(loc="upper right", fontsize=7.5)

    sci = man[man["era"] == "science"]
    if len(sci):
        first = float(sci["quiet_sun"].iloc[:20].median())
        last = float(sci["quiet_sun"].iloc[-20:].median())
        ax.annotate(f"science era: {first:.0f} to {last:.0f} DN/s "
                    f"({100 * (last - first) / first:+.0f}%)",
                    xy=(0.03, 0.05), xycoords="axes fraction", fontsize=8,
                    color=t["text_secondary"])

    # What a FIXED threshold would have meant, in the units that matter.
    ladder = list(cfg.preregistered.threshold_ladder)
    ref = float(man["quiet_sun"].iloc[0])
    for i, m in enumerate(ladder):
        lt, lv = _break_gaps(tt, m * man["quiet_sun"])
        ax2.plot(lt, lv, lw=1.4, color=t["sequential"][2 + i])
        ax2.axhline(m * ref, ls=":", lw=1.1, color=t["sequential"][2 + i])
        # Direct labels: identity is never colour alone, and a legend box here
        # would sit on top of the very lines it names.
        ax2.annotate(f"{m}x", xy=(1.0, m * float(man["quiet_sun"].iloc[-1])),
                     xycoords=("axes fraction", "data"), xytext=(4, 0),
                     textcoords="offset points", va="center", fontsize=7.5,
                     color=t["sequential"][2 + i], annotation_clip=False)
    ax2.set_title("The pre-registered ladder, in DN/s", fontsize=9)
    ax2.set_ylabel("threshold, DN/s")
    for a in (ax, ax2):
        a.xaxis.set_major_locator(mdates.YearLocator())
        a.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))

    caption(fig, "f02 - Every threshold in this project is a multiple of the "
                 "per-frame quiet-Sun median on the working grid. This is the "
                 "series that policy exists for, now measured on all frames "
                 "rather than on twelve annual samples. Right: the solid lines "
                 "track each frame's own quiet Sun; the dotted lines are the "
                 "same multiples of the first frame, i.e. what a fixed "
                 "threshold would have frozen in.", mode)
    return fig


def coverage_figure(man: pd.DataFrame, mode: str = "light"):
    """f03 -- longitude gap vs time: the measured definition of the window."""
    t = palette(mode)
    fig, ax = plt.subplots(figsize=(10, 3.6))
    tt = pd.to_datetime(man["t_obs"]).dt.tz_convert(None)
    ax.plot(tt, 100 * man["lon_gap_frac"], ".", ms=2.2,
            color=t["categorical"][0], alpha=0.7)
    _era_bands(ax, mode)
    ax.set_ylabel("longitude with no data, %")
    ax.set_title("Complete 360-degree coverage, and exactly where it ends")
    ax.axhline(0, color=t["grid"], lw=0.8)

    sci = man[man["era"] == "science"]
    if len(sci):
        bad = sci[sci["lon_gap_frac"] > 0]
        ax.annotate(
            f"{len(sci) - len(bad)} of {len(sci)} science frames read exactly "
            f"0.00%.  The {len(bad)} that do not are named:",
            xy=(0.03, 0.56), xycoords="axes fraction", fontsize=8,
            color=t["text_secondary"])
        # Name them. Three exceptional frames in 2446 is a result, and an
        # unlabelled outlier is an invitation to assume it is noise.
        for _, r in bad.iterrows():
            when = pd.Timestamp(r["t_obs"]).tz_convert(None)
            wedge = float(r.get("low_signal_wedge_deg", 0.0) or 0.0)
            tag = "D15, near-zero" if wedge > 0 else "D14, NaN"
            ax.annotate(f"{when:%Y-%m-%d}  {tag}",
                        xy=(when, 100 * r["lon_gap_frac"]),
                        xytext=(9, -3), textcoords="offset points",
                        ha="left", va="center", fontsize=7,
                        color=STATUS["critical"])
    ax.xaxis.set_major_locator(mdates.YearLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    caption(fig, "f03 - The science window is defined by this quantity and by "
                 "nothing else: three observers, no longitude gap. After "
                 "STEREO-B is lost the gap opens and never closes again. The "
                 "three named frames each lose one observer for a single "
                 "half-day; two of them reported 0.00% here until the D15 "
                 "floor was applied.", mode)
    return fig


def validity_figure(ds, man: pd.DataFrame, mode: str = "light"):
    """f04 -- mean coverage map per era: where the seams and the hole live."""
    t = palette(mode)
    eras = [e for e in ERA_ORDER if (man["era"] == e).any()]
    fig, axes = plt.subplots(len(eras), 1, figsize=(9, 1.9 * len(eras) + 0.6),
                             sharex=True, squeeze=False)
    lon, lat = grid.working_lon(), grid.working_lat()
    # Compute every era first, so one shared colour scale can be stretched to
    # the range the data actually occupies.  On a 0-1 scale all four eras are
    # the same pale colour and the seams -- the thing the figure is for -- are
    # invisible.
    maps = {era: ds["coverage"].isel(
                time=man.index[man["era"] == era].to_numpy()
            ).mean("time").values / (grid.BLOCK ** 2) for era in eras}
    vmin = min(float(np.percentile(m, 0.5)) for m in maps.values())
    for ax, era in zip(axes[:, 0], eras):
        idx = man.index[man["era"] == era].to_numpy()
        cov = maps[era]
        im = ax.imshow(cov, origin="lower", aspect="auto", vmin=vmin, vmax=1.0,
                       extent=[lon[0], lon[-1], lat[0], lat[-1]], cmap="magma")
        ax.set_ylabel("latitude")
        ax.set_title(f"{era.replace('_', ' ')}  ({len(idx)} frames)", fontsize=9)
        ax.grid(False)
        ax.axhline(60, color="#ffffff", lw=0.6, alpha=0.5)
        ax.axhline(-60, color="#ffffff", lw=0.6, alpha=0.5)
    axes[-1, 0].set_xlabel("Carrington longitude, deg")
    fig.colorbar(im, ax=axes[:, 0].tolist(), label="mean coverage fraction",
                 shrink=0.85)
    caption(fig, f"f04 - Mean per-cell coverage by era, on a stretched scale "
                 f"({vmin:.3f} to 1.000) because on a 0-1 scale all four eras "
                 f"look identical. The white lines mark |lat| = 60, the "
                 f"analysis band. Coverage is what weights a partially "
                 f"observed cell in W3; it is stored per frame rather than "
                 f"recovered later from 76 GB of native FITS.", mode)
    return fig


def qc_figure(man: pd.DataFrame, mode: str = "light"):
    """f05 -- the QC flags, the reprocessing batches, the compositing minute."""
    t = palette(mode)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.4))

    # (a) flag counts, including the ones that never fire.
    from ..io import naming
    counts = pd.Series(
        [f for fl in man["qc_flags"] for f in fl]).value_counts()
    counts = counts.reindex(naming.QC_FLAGS, fill_value=0)
    nz = counts.values > 0
    idx = np.arange(len(counts))
    axes[0].barh(idx[nz], counts.values[nz],
                 color=[STATUS["warning"] if v < 100 else t["categorical"][0]
                        for v in counts.values[nz]])
    # A flag that never fired gets NO bar -- a bar of nominal length for a
    # count of zero would read as a small positive count on a log axis.
    axes[0].plot(np.full(int((~nz).sum()), 0.55), idx[~nz], "o", ms=4,
                 mfc="none", mec=STATUS["good"], mew=1.2)
    axes[0].set_yticks(idx)
    axes[0].set_yticklabels([c.replace("_", " ") for c in counts.index], fontsize=7)
    axes[0].set_xscale("log")
    axes[0].set_xlim(0.45, max(counts.max() * 2.2, 10))
    axes[0].set_xlabel("frames flagged (log)")
    axes[0].set_title("QC flags over the harvest", fontsize=9)
    axes[0].grid(axis="x")
    axes[0].set_axisbelow(True)
    for i, v in enumerate(counts.values):
        axes[0].annotate("0, never fired" if v == 0 else f"{v}",
                         xy=(max(v, 0.55), i), xytext=(5, 0),
                         textcoords="offset points", va="center", fontsize=7,
                         color=STATUS["good"] if v == 0 else t["text_secondary"])

    # (b) reprocessing batch against observation date (defect D3).
    tt = pd.to_datetime(man["t_obs"]).dt.tz_convert(None)
    batch = pd.to_datetime(man["last_modified"]).dt.to_period("M").astype(str)
    for i, b in enumerate(sorted(batch.unique())):
        sel = batch == b
        axes[1].plot(tt[sel], np.full(int(sel.sum()), i), "|", ms=8,
                     color=t["categorical"][i % len(t["categorical"])], label=b)
    axes[1].set_yticks(range(len(batch.unique())))
    axes[1].set_yticklabels(sorted(batch.unique()), fontsize=7)
    axes[1].set_title("Reprocessing batch vs observation date", fontsize=9)
    axes[1].set_xlabel("observation date")
    axes[1].xaxis.set_major_locator(mdates.YearLocator(2))
    axes[1].xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    axes[1].grid(axis="x")

    # (c) the compositing minute: an unexplained processing marker.
    minute = tt.dt.minute
    for i, m in enumerate(sorted(minute.value_counts().head(3).index)):
        sel = minute == m
        axes[2].plot(tt[sel], np.full(int(sel.sum()), m), "|", ms=8,
                     color=t["categorical"][i], label=f":{m:02d}  ({int(sel.sum())})")
    axes[2].set_ylabel("compositing minute")
    axes[2].set_title("Three compositing-minute families, unexplained", fontsize=9)
    axes[2].legend(fontsize=7, loc="center left")
    axes[2].set_xlabel("observation date")
    axes[2].xaxis.set_major_locator(mdates.YearLocator(2))
    axes[2].xaxis.set_major_formatter(mdates.DateFormatter("%Y"))

    caption(fig, "f05 - Left: no frame is dropped on a flag; the flag is "
                 "recorded and counted. Middle: the whole pre-2015 archive, "
                 "the entire science window included, was reprocessed in one "
                 "batch, so defect D3 introduces no boundary inside it.", mode)
    return fig
