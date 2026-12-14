"""The W2 figure set: where the observers were, and what that explains.

Every figure is built from a W2 product -- the ephemeris table, the seam table
or the cube -- never from a number typed into this file.  The two carrying new
information are f02 (defect D9 resolved into an annual curve) and f04 (the
missing-observer wedges, which name the absent observer from geometry alone).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from matplotlib import dates as mdates
from matplotlib import pyplot as plt

from .. import grid
from ..geometry import emission
from .style import STATUS, caption, palette

OBS = [("Earth", "earth", "Earth / SDO"),
       ("STEREO-A", "stereoa", "STEREO-A"),
       ("STEREO-B", "stereob", "STEREO-B")]


def _wide(obs: pd.DataFrame) -> pd.DataFrame:
    key = {"Earth": "earth", "STEREO-A": "stereoa", "STEREO-B": "stereob"}
    w = obs.pivot(index="t_obs", columns="observer",
                  values=["carr_lon", "carr_lat", "r_au"])
    w.columns = [f"{a}_{key[b]}" for a, b in w.columns]
    return w.reset_index()


def observer_figure(obs: pd.DataFrame, mode: str = "light"):
    """f01 -- separation from sub-Earth, latitude and distance, over the window."""
    p = palette(mode)
    w = _wide(obs)
    t = pd.to_datetime(w.t_obs, utc=True)
    fig, axes = plt.subplots(3, 1, figsize=(9, 8.2), sharex=True)

    ax = axes[0]
    for i, (name, key, label) in enumerate(OBS[1:], start=1):
        sep = grid.lon_delta(w[f"carr_lon_{key}"], w["carr_lon_earth"])
        ax.plot(t, sep, lw=1.4, color=p["categorical"][i], label=label)
    ax.axhline(0, color=p["grid"], lw=1)
    ax.set_ylabel("separation from sub-Earth (deg)")
    ax.legend(loc="center left", frameon=False)
    ax.set_title("Where the three observers were, from mirrored SPICE kernels")
    ax.text(0.015, 0.06, "STEREO-A leads (+), STEREO-B trails (-)",
            transform=ax.transAxes, fontsize=8, color=p["text_secondary"])

    ax = axes[1]
    for i, (name, key, label) in enumerate(OBS):
        ax.plot(t, w[f"carr_lat_{key}"], lw=1.3, color=p["categorical"][i], label=label)
    ax.axhline(0, color=p["grid"], lw=1)
    ax.set_ylabel("sub-observer latitude B0 (deg)")
    ax.legend(loc="upper right", ncol=3, frameon=False, fontsize=8)

    ax = axes[2]
    for i, (name, key, label) in enumerate(OBS):
        ax.plot(t, w[f"r_au_{key}"], lw=1.3, color=p["categorical"][i], label=label)
    ax.set_ylabel("heliocentric distance (AU)")
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))

    caption(fig, "f01  Observer geometry per frame. The distances differ enough "
                 "(A ~0.96 AU, B ~1.04 AU) that the finite-distance emission-angle "
                 "correction is not the same for the two spacecraft -- which is "
                 "exactly where the seams are decided.", mode)
    return fig


def d9_figure(obs: pd.DataFrame, mode: str = "light"):
    """f02 -- defect D9: the closed form's error is an annual curve."""
    from ..geometry.ephemeris import l0_closed_form_error

    p = palette(mode)
    t = pd.DatetimeIndex(pd.to_datetime(obs.t_obs.unique(), utc=True)).sort_values()
    err = l0_closed_form_error(t)
    d = err.delta_deg.values
    ty = (t - t[0]).total_seconds().values / (365.25 * 86400)
    A = np.column_stack([np.ones_like(ty), np.cos(2 * np.pi * ty), np.sin(2 * np.pi * ty)])
    coef, *_ = np.linalg.lstsq(A, d, rcond=None)
    model = A @ coef
    amp = float(np.hypot(coef[1], coef[2]))

    fig, axes = plt.subplots(2, 1, figsize=(9, 5.8), sharex=True,
                             gridspec_kw={"height_ratios": [2.2, 1]})
    ax = axes[0]
    ax.plot(t, d, lw=0.8, color=p["categorical"][0], label="sunpy - closed form")
    ax.plot(t, model, lw=2.0, color=p["categorical"][1],
            label=f"annual term, amplitude {amp:.2f} deg")
    ax.axhline(0, color=p["grid"], lw=1)
    ax.set_ylabel("L0 difference (deg)")
    ax.legend(loc="upper right", frameon=False)
    ax.set_title("Defect D9 resolved: the closed form's error is Earth's eccentricity")

    ax = axes[1]
    ax.plot(t, d - model, lw=0.8, color=p["text_secondary"])
    ax.axhline(0, color=p["grid"], lw=1)
    ax.set_ylabel("residual (deg)")
    ax.set_ylim(-1.0, 1.0)
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))

    caption(fig, "f02  W0 pinned a 1.79 deg three-way disagreement and did not "
                 "adjudicate. It is not a disagreement about convention: the "
                 "closed form advances the sub-Earth longitude at a uniform "
                 "synodic rate, and Earth's orbital angular velocity is not "
                 "uniform. sunpy is right; the closed form is an approximation "
                 "with a computable annual error.", mode)
    return fig


def mu_figure(obs: pd.DataFrame, mode: str = "light", index: int | None = None):
    """f03 -- one frame's emission-angle map, winner map and seams."""
    p = palette(mode)
    w = _wide(obs)
    w = w[np.isfinite(w.carr_lon_stereob)].reset_index(drop=True)
    i = len(w) // 2 if index is None else index
    r = w.iloc[i]
    st = {name: (float(r[f"carr_lon_{k}"]), float(r[f"carr_lat_{k}"]),
                 float(r[f"r_au_{k}"])) for name, k, _ in OBS}
    mu = emission.nearest_mu(st)
    win = emission.winner_map(st)
    lon, lat = grid.working_lon(), grid.working_lat()
    ext = [lon[0], lon[-1], lat[0], lat[-1]]

    fig, axes = plt.subplots(2, 1, figsize=(9, 6.6), sharex=True)
    im = axes[0].imshow(mu, origin="lower", extent=ext, aspect="auto",
                        cmap="magma", vmin=0, vmax=1)
    fig.colorbar(im, ax=axes[0], label="mu = cos(emission angle)", pad=0.015)
    axes[0].set_ylabel("latitude (deg)")
    axes[0].set_title(f"Emission angle and observer territory, "
                      f"{pd.Timestamp(r.t_obs):%Y-%m-%d %H:%M} UT")

    from matplotlib.colors import ListedColormap
    cols = [p["surface"]] + [p["categorical"][k] for k in range(3)]
    axes[1].imshow(win, origin="lower", extent=ext, aspect="auto",
                   cmap=ListedColormap(cols), vmin=-0.5, vmax=3.5,
                   interpolation="nearest")
    for k, (name, key, label) in enumerate(OBS):
        axes[1].axvline(float(r[f"carr_lon_{key}"]), color=p["text_primary"],
                        lw=1.0, ls="--")
        axes[1].text(float(r[f"carr_lon_{key}"]), 70, f" {label}", fontsize=8,
                     color=p["text_primary"], rotation=90, va="top")
    axes[1].set_ylabel("latitude (deg)")
    axes[1].set_xlabel("Carrington longitude (deg)")

    caption(fig, "f03  Top: cos(emission angle) to the best-placed observer, the "
                 "covariate hazard H1 must be regressed against. Bottom: which "
                 "observer that is. The joins between the three territories are "
                 "the compositor's seams; dashed lines mark the sub-observer "
                 "longitudes.", mode)
    return fig


def wedge_figure(rows: list[dict], mode: str = "light"):
    """f04 -- the three one-observer frames: measured hole vs predicted."""
    p = palette(mode)
    fig, axes = plt.subplots(len(rows), 1, figsize=(9, 1.5 * len(rows) + 2.4),
                             sharex=True)
    axes = np.atleast_1d(axes)
    for ax, r in zip(axes, rows):
        for y, (a, b), col, lab in ((0.62, r["measured_lon"], p["categorical"][0],
                                     "measured hole"),
                                    (0.28, r["predicted_lon"], p["categorical"][1],
                                     "predicted")):
            segs = [(a, b)] if a <= b else [(a, 360.0), (0.0, b)]
            for s0, s1 in segs:
                ax.barh(y, s1 - s0, left=s0, height=0.22, color=col,
                        label=lab if s0 == segs[0][0] else None)
        for k, (name, key, label) in enumerate(OBS):
            if np.isfinite(r["states"][name][0]):
                ax.axvline(r["states"][name][0], color=p["text_primary"], lw=0.9, ls=":")
        ax.set_yticks([])
        ax.set_ylim(0, 1)
        ax.set_xlim(0, 360)
        ax.set_ylabel(pd.Timestamp(r["t_obs"]).strftime("%Y-%m-%d\n%H:%M"),
                      rotation=0, ha="right", va="center", fontsize=8)
        ax.text(0.01, 0.9, f"missing: {r['missing']}   "
                           f"cutoff {r['cutoff_deg']:.0f} deg   "
                           f"Jaccard {r['jaccard']:.2f}",
                transform=ax.transAxes, fontsize=8, va="top",
                color=STATUS["good"] if r["jaccard"] > 0.6 else STATUS["warning"])
    axes[0].legend(loc="upper right", ncol=2, frameon=False, fontsize=8)
    axes[0].set_title("Which observer went missing, from geometry alone")
    axes[-1].set_xlabel("Carrington longitude (deg)")
    caption(fig, "f04  On the three science frames that lose an observer for one "
                 "half-day (defects D14 and D15), the region no remaining observer "
                 "can see is burned into the data as a hole. Predicting it names "
                 "the absent observer and measures the compositor's effective limb "
                 "cutoff. Dotted lines are the sub-observer longitudes.", mode)
    return fig


def seam_figure(seam: pd.DataFrame, mode: str = "light"):
    """f05 -- the seam residual against time: the Carrington-convention test."""
    p = palette(mode)
    t = pd.to_datetime(seam.t_obs, utc=True)
    res = seam.mu_resid_mean.values
    ty = (t - t.min()).dt.total_seconds().values / (365.25 * 86400)
    ok = np.isfinite(res)
    A = np.column_stack([np.ones(ok.sum()), np.cos(2 * np.pi * ty[ok]),
                         np.sin(2 * np.pi * ty[ok])])
    coef, *_ = np.linalg.lstsq(A, res[ok], rcond=None)
    amp = float(np.hypot(coef[1], coef[2]))
    grid_t = np.linspace(ty.min(), ty.max(), 400)
    model = (coef[0] + coef[1] * np.cos(2 * np.pi * grid_t)
             + coef[2] * np.sin(2 * np.pi * grid_t))

    fig, axes = plt.subplots(2, 1, figsize=(9, 6.0), sharex=True)
    ax = axes[0]
    ax.scatter(t, res, s=7, color=p["categorical"][0], alpha=0.55,
               label="measured - predicted seam longitude")
    ax.plot(t.min() + pd.to_timedelta(grid_t * 365.25, unit="D"), model, lw=2.2,
            color=p["categorical"][1], label=f"annual term, amplitude {amp:.2f} deg")
    ax.axhline(0, color=p["grid"], lw=1)
    ax.set_ylabel("seam residual (deg)")
    ax.legend(loc="upper right", frameon=False, fontsize=8)
    ax.set_title("Does the map grid use the same Carrington convention we do?")

    ax = axes[1]
    ax.scatter(t, seam.mu_ratio, s=7, color=p["categorical"][2], alpha=0.55)
    ax.axhline(1.0, color=STATUS["warning"], lw=1.2, ls="--")
    ax.text(0.012, 0.9, "1.0 = no more gradient at the seam than anywhere else",
            transform=ax.transAxes, fontsize=8, va="top", color=p["text_secondary"])
    ax.set_ylabel("seam / control gradient")
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))

    caption(fig, "f05  The compositor placed every pixel at a Carrington longitude "
                 "using its own ephemeris. If it used the uniform-rate closed form, "
                 "the residual would carry an annual term of ~1.4 deg -- a "
                 "systematic in the coordinate Headline B measures. The lower panel "
                 "is the honesty check: how visible the seams are at all, against a "
                 "shuffled-longitude control.", mode)
    return fig


def all_figures(obs: pd.DataFrame, seam: pd.DataFrame | None, out_dir):
    """Render the whole set, light and dark."""
    from .style import save_both_modes
    made = []
    made += save_both_modes(lambda m: observer_figure(obs, m), out_dir,
                            "f01_observer_geometry")
    made += save_both_modes(lambda m: d9_figure(obs, m), out_dir,
                            "f02_d9_annual_curve")
    made += save_both_modes(lambda m: mu_figure(obs, m), out_dir,
                            "f03_mu_and_winner")
    rows = _wedge_rows(obs)
    if rows:
        made += save_both_modes(lambda m: wedge_figure(rows, m), out_dir,
                                "f04_missing_observer_wedges")
    if seam is not None and len(seam):
        made += save_both_modes(lambda m: seam_figure(seam, m), out_dir,
                                "f05_seam_residual")
    return made


def _wedge_rows(obs: pd.DataFrame) -> list[dict]:
    """Re-run the wedge fit on the three one-observer frames, for f04."""
    from ..config import load_config
    from ..geometry import seams as _seams
    from ..io import store

    cfg = load_config()
    cube_path = cfg.path("cubes") / "euv304_harvest_0p4.zarr"
    if not cube_path.exists():
        return []
    ds = store.open_cube(cube_path)
    w = _wide(obs)
    w["t_obs"] = pd.to_datetime(w.t_obs, utc=True)
    out = []
    for ts in ("2013-03-11T12:06:15", "2012-03-25T00:06:15", "2011-10-27T00:16:15"):
        t = pd.Timestamp(ts, tz="UTC")
        row = w[w.t_obs == t]
        if row.empty:
            continue
        r = row.iloc[0]
        st = {name: (float(r[f"carr_lon_{k}"]), float(r[f"carr_lat_{k}"]),
                     float(r[f"r_au_{k}"])) for name, k, _ in OBS}
        frame = ds.euv304.sel(time=np.datetime64(ts)).values
        best = _seams.fit_limb_cutoff(frame, st)[0]
        out.append({**best, "t_obs": t, "states": st})
    return out
