#!/usr/bin/env python
"""Independent cross-checks of the W2 geometry.

Nothing here checks a W2 product against another W2 product.  Every expected
value comes from somewhere W2 did not write --

  * **JPL Horizons**, a completely independent ephemeris, put through the
    SAME Carrington conversion so that any disagreement is about where the
    spacecraft was and not about what Carrington means;
  * **the pixels themselves**: on the three science frames where one observer
    contributed nothing (defects D14, D15), the region no remaining observer
    could see is burned into the data as a hole, so the ephemeris can be
    checked against a shape the data already contains;
  * **the burned-in PNG markers**, the data provider's own geometry;
  * **the research notes' linear-drift model** (A at +110 deg, B at -117 deg
    from sub-Earth on 2012-03-01, good to ~5 deg) and the W0-pinned marker
    reading of 48.4 deg;
  * **grid.SUB_SPACECRAFT_SIGN**, asserted on every frame rather than trusted
    as a docstring -- the notes record getting that sign backwards once.

This script reaches the network (Horizons).  That is exactly why it is NOT in
``run_w2.sh``: a product must never be able to stall on a web service.

Exit status is 0 only if every check passes.

    python pipelines/verify_w2.py
    python pipelines/verify_w2.py --sample 365      # Horizons epochs to compare
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai import grid                               # noqa: E402
from stereo_butterflai.config import load_config                 # noqa: E402
from stereo_butterflai.geometry import emission, ephemeris, seams  # noqa: E402
from stereo_butterflai.io import store, tables                   # noqa: E402
from build_geometry import OBS_KEY, geometry_dir, frames_path, states_for  # noqa: E402

# W0 pinned these as the three legs of defect D9 (tests/test_ephemeris.py).
D9_TIME = "2012-03-01T00:06:15"
# The annual amplitude the closed-form L0 imprints, measured in section 2.
# Section 9 tests it as a hypothesis against the compositor's own longitudes.
CLOSED_FORM_ANNUAL = 1.914

D9_SUNPY = 47.57
D9_CLOSED = 46.61
D9_PNG_MARKER = 48.4

# research_notes/.../own_data_measurements.md section 10: the two spacecraft
# dots sat +110 and -117 deg from the sub-Earth point on 2012-03-01, from a
# linear drift model anchored on the 2011-02-06 quadrature, good to ~5 deg.
NOTES_SEP = {"STEREO-A": +110.0, "STEREO-B": -117.0}
NOTES_TOL = 5.0

# The three science frames that lose an observer for one half-day.
WEDGE_FRAMES = ["2013-03-11T12:06:15",      # D14, NaN
                "2012-03-25T00:06:15",      # D15, near-zero noise
                "2011-10-27T00:16:15"]      # D15, near-zero noise


class Checker:
    def __init__(self) -> None:
        self.failed: list[str] = []

    def __call__(self, ok: bool, msg: str) -> None:
        print(("  PASS  " if ok else "  FAIL  ") + msg)
        if not ok:
            self.failed.append(msg)

    def section(self, title: str) -> None:
        print(f"\n--- {title} " + "-" * max(0, 62 - len(title)))


def annual_fit(t_years: np.ndarray, y: np.ndarray):
    """Least-squares ``a + b cos(2 pi t) + c sin(2 pi t)``; t in years."""
    ok = np.isfinite(y)
    A = np.column_stack([np.ones(ok.sum()),
                         np.cos(2 * np.pi * t_years[ok]),
                         np.sin(2 * np.pi * t_years[ok])])
    coef, *_ = np.linalg.lstsq(A, y[ok], rcond=None)
    model = A @ coef
    amp = float(np.hypot(coef[1], coef[2]))
    resid = float(np.std(y[ok] - model))
    return amp, float(coef[0]), resid


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sample", type=int, default=365,
                    help="epochs to compare against Horizons (0 = all)")
    ap.add_argument("--no-network", action="store_true",
                    help="skip the Horizons checks")
    a = ap.parse_args()

    cfg = load_config()
    gdir = geometry_dir()
    c = Checker()

    obs = tables.read_table(gdir / "observers.parquet")
    obs["t_obs"] = pd.to_datetime(obs["t_obs"], utc=True)
    wide = obs.pivot(index="t_obs", columns="observer",
                     values=["carr_lon", "carr_lat", "r_au"])
    wide.columns = [f"{x}_{OBS_KEY[y]}" for x, y in wide.columns]
    wide = wide.reset_index()
    times = pd.DatetimeIndex(wide["t_obs"])

    # ------------------------------------------------------------------
    c.section("1. SPICE against JPL Horizons, two independent ephemerides")
    tol = float(cfg.geometry["horizons_tol_deg"])
    if a.no_network:
        print("  SKIP  --no-network")
    else:
        n = len(times) if a.sample == 0 else min(a.sample, len(times))
        idx = np.unique(np.linspace(0, len(times) - 1, n).round().astype(int))
        ts = times[idx]
        print(f"  comparing {len(ts)} of {len(times)} epochs "
              f"({'all' if a.sample == 0 else 'sampled'})", flush=True)
        try:
            hz = ephemeris.horizons_states(ts)
        except Exception as exc:                        # noqa: BLE001
            c(False, f"Horizons unreachable: {type(exc).__name__}: {exc}")
            hz = None
        if hz is not None:
            hz["t_obs"] = pd.to_datetime(hz["t_obs"], utc=True)
            sp = obs[obs.t_obs.isin(ts)]
            m = sp.merge(hz, on=["t_obs", "observer"], suffixes=("_sp", "_hz"))
            for name in cfg.geometry["observers"]:
                sub = m[m.observer == name]
                d = grid.lon_delta(sub.carr_lon_sp, sub.carr_lon_hz)
                dlat = (sub.carr_lat_sp - sub.carr_lat_hz).values
                both = np.isfinite(d) & np.isfinite(dlat)
                if not both.any():
                    c(name == "STEREO-B",
                      f"{name}: no overlapping finite epochs "
                      f"(expected only for STEREO-B after contact loss)")
                    continue
                mx = float(np.nanmax(np.abs(d[both])))
                mxlat = float(np.nanmax(np.abs(dlat[both])))
                c(mx < tol and mxlat < tol,
                  f"{name:9s} max |dlon| {mx:.6f} deg, max |dlat| {mxlat:.6f} deg "
                  f"over {int(both.sum())} epochs (tol {tol})")

    # ------------------------------------------------------------------
    c.section("2. defect D9: the closed form's error is an annual curve")
    err = ephemeris.l0_closed_form_error(times)
    t_years = (times - times[0]).total_seconds().values / (365.25 * 86400)
    amp, mean, resid = annual_fit(t_years, err.delta_deg.values)
    c(abs(err.delta_deg.std() - 1.37) < 0.3,
      f"sunpy - closed form: mean {err.delta_deg.mean():+.3f} deg, "
      f"std {err.delta_deg.std():.3f}, range {err.delta_deg.min():+.2f} .. "
      f"{err.delta_deg.max():+.2f}")
    c(1.0 < amp < 2.0,
      f"an annual term of amplitude {amp:.3f} deg explains it "
      f"(Earth's eccentricity predicts an annual term of ORDER 1.4 deg -- same size and sign, a first-order estimate, not the measurement)")
    c(resid < 0.5 * amp,
      f"residual about that annual term is {resid:.3f} deg, "
      f"{resid / amp:.2f} of its amplitude -- structure, not scatter")
    one = err[err.t_obs == pd.Timestamp(D9_TIME, tz="UTC")]
    if len(one):
        c(abs(float(one.l0_sunpy.iloc[0]) - D9_SUNPY) < 0.02 and
          abs(float(one.l0_closed_form.iloc[0]) - D9_CLOSED) < 0.02,
          f"at {D9_TIME} the two W0-pinned values are reproduced: "
          f"{float(one.l0_sunpy.iloc[0]):.2f} and "
          f"{float(one.l0_closed_form.iloc[0]):.2f} deg")

    # ------------------------------------------------------------------
    c.section("3. the sign convention, on every science frame")
    sign = ephemeris.check_sign_convention(wide)
    # "A leads Earth, B trails" is a statement about a signed separation, and a
    # signed separation is only DEFINED while |sep| < 180.  STEREO-A's lead
    # grows ~22 deg/yr and passes 180 in the post-gap tail, after which the
    # same geometry reads as a large NEGATIVE separation.  Asserting the sign
    # there would be asserting that a wrap is a defect, so the assertion is
    # made where the science lives and the wrap is reported as geometry.
    era = load_config().raw["era"]["science"]
    s_start = pd.Timestamp(era["start"], tz="UTC")
    s_end = pd.Timestamp(era["end"], tz="UTC")
    in_sci = (sign["t_obs"] >= s_start) & (sign["t_obs"] <= s_end)
    for key, name in (("stereoa", "STEREO-A"), ("stereob", "STEREO-B")):
        col = f"sign_ok_{key}"
        if col not in sign:
            continue
        sub = sign[in_sci]
        n_ok = int(sub[col].sum())
        sep = sub[f"sep_{key}_deg"]
        c(bool(sub[col].all()),
          f"{name}: {grid.SUB_SPACECRAFT_SIGN[name]:+d} sign holds on "
          f"{n_ok}/{len(sub)} science frames; separation runs "
          f"{np.nanmin(sep):+.1f} .. {np.nanmax(sep):+.1f} deg")
    tail = sign[~in_sci]
    if len(tail):
        wrapped = tail[~tail["sign_ok_stereoa"]]
        if len(wrapped):
            c(True,
              f"outside the science window STEREO-A's lead passes 180 deg and "
              f"wraps on {len(wrapped)}/{len(tail)} frames, first at "
              f"{wrapped['t_obs'].min():%Y-%m-%d} -- geometry, not a defect")

    # ------------------------------------------------------------------
    c.section("4. the research notes' linear-drift model")
    row = wide[wide.t_obs == pd.Timestamp(D9_TIME, tz="UTC")]
    if len(row):
        r = row.iloc[0]
        for name, key in (("STEREO-A", "stereoa"), ("STEREO-B", "stereob")):
            sep = float(grid.lon_delta(r[f"carr_lon_{key}"], r["carr_lon_earth"]))
            c(abs(sep - NOTES_SEP[name]) < NOTES_TOL,
              f"{name} sits {sep:+.1f} deg from sub-Earth; the notes' drift "
              f"model says {NOTES_SEP[name]:+.0f} (tol {NOTES_TOL:.0f})")

    # ------------------------------------------------------------------
    c.section("5. the missing-observer wedges, against the pixels")
    cube = store.open_cube(cfg.path("cubes") / "euv304_harvest_0p4.zarr")
    for ts_str in WEDGE_FRAMES:
        t = pd.Timestamp(ts_str, tz="UTC")
        row = wide[wide.t_obs == t]
        if row.empty:
            c(False, f"{ts_str}: not in the ephemeris table")
            continue
        st = states_for(row.iloc[0])
        frame = cube.euv304.sel(time=np.datetime64(ts_str)).values
        best = seams.fit_limb_cutoff(frame, st)[0]
        ml0, ml1 = best["measured_lon"]
        pl0, pl1 = best["predicted_lon"]
        c(best["jaccard"] > 0.6,
          f"{ts_str[:16]}: missing = {best['missing']:9s} "
          f"(Jaccard {best['jaccard']:.3f}, cutoff {best['cutoff_deg']:.1f} deg); "
          f"measured {ml0:.1f}->{ml1:.1f} ({best['measured_width_deg']:.1f} deg) "
          f"vs predicted {pl0:.1f}->{pl1:.1f} ({best['predicted_width_deg']:.1f})")

    # ------------------------------------------------------------------
    c.section("6. the winner map, and 'nobody'")
    sample = wide.iloc[np.linspace(0, len(wide) - 1, 40).round().astype(int)]
    bad_nobody = 0
    for _, r in sample.iterrows():
        st = states_for(r)
        w = emission.winner_map(st)
        mu = emission.nearest_mu(st)
        if ((w == emission.NOBODY) != ~np.isfinite(mu)).any():
            bad_nobody += 1
    c(bad_nobody == 0,
      f"'nobody' in the winner map is exactly where mu is NaN, on "
      f"{len(sample)} sampled frames")
    three = wide[np.isfinite(wide.carr_lon_stereob)]
    r = three.iloc[len(three) // 2]
    w = emission.winner_map(states_for(r))
    frac = float((w == emission.NOBODY).mean())
    c(frac < 0.01,
      f"with three observers only {frac * 100:.3f}% of the sphere is unseen")

    # ------------------------------------------------------------------
    c.section("7. the stored cube is what the function returns")
    gcube_path = gdir / "geom_0p4.zarr"
    if gcube_path.exists():
        g = store.open_cube(gcube_path)
        rng = np.random.default_rng(7)
        picks = rng.choice(len(wide), size=min(12, len(wide)), replace=False)
        bad = 0
        for i in sorted(picks):
            st = states_for(wide.iloc[i])
            mu = emission.nearest_mu(st)
            win = emission.winner_map(st)
            smu = g.mu.isel(time=int(i)).values
            swin = g.winner.isel(time=int(i)).values
            same_mu = np.array_equal(mu, smu, equal_nan=True)
            if not (same_mu and np.array_equal(win, swin)):
                bad += 1
        c(bad == 0,
          f"mu and winner are bitwise identical to emission.nearest_mu / "
          f"winner_map on {len(picks)} random frames")
    else:
        print(f"  SKIP  no geometry cube at {gcube_path}")

    # ------------------------------------------------------------------
    c.section("8. the PNG markers, the provider's own geometry")
    mk_path = cfg.path("data_root") / "raw" / "png_markers" / "markers.parquet"
    if not mk_path.exists():
        print(f"  SKIP  no marker table at {mk_path}")
    else:
        mk = tables.read_table(mk_path)
        mk["t_obs"] = pd.to_datetime(mk["t_obs"], utc=True)
        # The sub-observer markers are small isolated dots (2-3 px).  There are
        # ~100 annotation components per frame, so "the nearest one is within a
        # degree" is NOT evidence on its own: with that many, chance alone gets
        # close.  The control is the identical statistic at random longitudes.
        dots = mk[(mk.family == "dot") & (mk.npix <= 4)]
        rng = np.random.default_rng(11)
        rows, ctrl = [], []
        for t, grp in dots.groupby("t_obs"):
            near = wide.iloc[(wide.t_obs - t).abs().argsort().iloc[0]]
            if abs((near.t_obs - t).total_seconds()) > 6 * 3600:
                continue
            lons = grp.lon.values
            if not len(lons):
                continue
            for name, key in (("Earth", "earth"), ("STEREO-A", "stereoa"),
                              ("STEREO-B", "stereob")):
                truth = near[f"carr_lon_{key}"]
                if not np.isfinite(truth):
                    continue
                rows.append({"observer": name, "t_obs": t, "n_dots": len(lons),
                             "best_deg": float(np.min(np.abs(
                                 grid.lon_delta(lons, truth))))})
                for fake in rng.uniform(0, 360, 20):
                    ctrl.append(float(np.min(np.abs(grid.lon_delta(lons, fake)))))
        h = pd.DataFrame(rows)
        control = float(np.median(ctrl)) if ctrl else float("nan")
        print(f"  {h.t_obs.nunique()} frames, median {h.n_dots.median():.0f} "
              f"candidate dots each")
        print(f"  control: nearest dot to a RANDOM longitude is a median "
              f"{control:.2f} deg away")
        for name in ("Earth", "STEREO-A", "STEREO-B"):
            sub = h[h.observer == name]
            if sub.empty:
                continue
            med = float(sub.best_deg.median())
            c(med < 1.0 and med < control / 3,
              f"{name:9s}: nearest dot is a median {med:.2f} deg from the SPICE "
              f"longitude over {len(sub)} frames -- {control / med:.0f}x closer "
              f"than the control (PNG pixel is 0.36 deg)")
        earth = h[h.observer == "Earth"]
        if not earth.empty:
            # The claim under test is NOT "every marker is close" -- it is that
            # the W0-pinned PNG reading differs from sunpy by an amount typical
            # of READING a 2-3 px dot off a 0.36 deg/px image, rather than by a
            # difference of convention.  So the gap is compared against the
            # distribution of marker errors actually measured here.  Asserting
            # on the worst marker would test the decoder's tail, not D9.
            gap = abs(float(grid.lon_delta(D9_PNG_MARKER, D9_SUNPY)))
            p90 = float(earth.best_deg.quantile(0.90))
            med = float(earth.best_deg.median())
            c(gap <= p90,
              f"the W0-pinned {D9_PNG_MARKER} deg reading sits inside the "
              f"marker-reading error: it is {gap:.2f} deg from sunpy's "
              f"{D9_SUNPY}, against a measured Earth-marker error of median "
              f"{med:.2f} and 90th percentile {p90:.2f} deg -- that leg of D9 "
              f"is reading error, not a convention difference")

    # ------------------------------------------------------------------
    c.section("9. the seams, and the grid's own Carrington convention")
    seam_path = gdir / "seams.parquet"
    if not seam_path.exists():
        print(f"  SKIP  no seam table at {seam_path}")
    else:
        sdf = tables.read_table(seam_path)
        sdf["t_obs"] = pd.to_datetime(sdf["t_obs"], utc=True)
        ratio = float(sdf.mu_ratio.median())
        print(f"  seam/control gradient ratio: median {ratio:.3f} "
              f"over {len(sdf)} frames")
        res = sdf.mu_resid_mean.values
        ty = (sdf.t_obs - sdf.t_obs.min()).dt.total_seconds().values / (365.25 * 86400)
        ramp, rmean, rres = annual_fit(ty, res)
        print(f"  seam residual: mean {np.nanmean(res):+.3f} deg, "
              f"std {np.nanstd(res):.3f}")

        # An amplitude with no uncertainty excludes nothing, and EXCLUDING the
        # closed-form convention is the whole point: if the compositor had used
        # it, every longitude in the cube would carry an annual wobble of the
        # size measured in section 2 -- a systematic in the exact coordinate
        # Headline B measures.  So the fit covariance is propagated onto
        # hypot(b, c) and the closed form is tested as a hypothesis.
        ok = np.isfinite(res)
        A = np.column_stack([np.ones(ok.sum()), np.cos(2 * np.pi * ty[ok]),
                             np.sin(2 * np.pi * ty[ok])])
        cf, *_ = np.linalg.lstsq(A, res[ok], rcond=None)
        cov = (res[ok] - A @ cf).var(ddof=3) * np.linalg.inv(A.T @ A)
        b, cc = cf[1], cf[2]
        amp = float(np.hypot(b, cc))
        sig = float(np.sqrt((b * b * cov[1, 1] + cc * cc * cov[2, 2]
                             + 2 * b * cc * cov[1, 2]) / (amp * amp)))
        n_sigma = (CLOSED_FORM_ANNUAL - amp) / sig
        print(f"  annual term in the residual: amplitude {amp:.3f} +/- "
              f"{sig:.3f} deg ({amp / sig:.1f} sigma from zero)")
        print(f"  the closed-form convention would give "
              f"{CLOSED_FORM_ANNUAL:.3f} deg (measured in section 2)")
        c(n_sigma > 5,
          f"the compositor did NOT use the closed form: its {CLOSED_FORM_ANNUAL:.3f} "
          f"deg annual term is excluded at {n_sigma:.0f} sigma, so the cube's "
          f"longitudes carry no annual systematic -- the risk Headline B could "
          f"not have absorbed")
        print(f"  NOTE: this bound rests on the DE-TILTED STACK over "
              f"{len(sdf)} frames, not on a per-frame seam detection: the "
              f"per-frame seam/control ratio is {ratio:.3f}, i.e. no "
              f"detectable seam at 304 A.")

    # ------------------------------------------------------------------
    print()
    if c.failed:
        print(f"{len(c.failed)} CHECK(S) FAILED")
        for f in c.failed:
            print("  - " + f)
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
