#!/usr/bin/env python
"""Every number in the W2 report, printed from the products.

If a number appears in ``docs/results/w2-geometry.md`` it is printed here or
by ``verify_w2.py``, so the report can be checked against the products rather
than trusted.

    python pipelines/w2_report_numbers.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai import grid                                  # noqa: E402
from stereo_butterflai.config import (GEOMETRY_SECTIONS, INGEST_SECTIONS,  # noqa: E402
                                      config_hash, load_config, section_hash)
from stereo_butterflai.geometry import emission, ephemeris, kernels, seams  # noqa: E402
from stereo_butterflai.io import store, tables                      # noqa: E402
from build_geometry import OBS_KEY, geometry_dir, states_for         # noqa: E402

WEDGES = ["2013-03-11T12:06:15", "2012-03-25T00:06:15", "2011-10-27T00:16:15"]


# The annual amplitude the closed-form L0 would imprint on the compositor's
# longitudes, measured in section 3 of this same script.  Section 6 excludes it.
CLOSED_FORM_ANNUAL = 1.914


def head(t: str) -> None:
    print(f"\n{t}\n" + "=" * len(t))


def main() -> int:
    cfg = load_config()
    gdir = geometry_dir()

    head("0. hashes")
    print(f"  config_hash (whole file) {config_hash(cfg.raw)}")
    print(f"  section  ingest          {section_hash(cfg.raw, INGEST_SECTIONS)}")
    print(f"  section  geometry        {section_hash(cfg.raw, GEOMETRY_SECTIONS)}")

    head("1. the kernel mirror")
    rows = kernels.kernel_rows()
    total = sum(r["bytes"] for r in rows)
    here = sum(1 for r in rows if r["path"].exists())
    print(f"  {len(rows)} kernels pinned, {here} mirrored, {total / 1e6:.1f} MB")
    with kernels.furnsh() as sp:
        for name, naif in cfg.geometry["naif_ids"].items():
            sp_cov = kernels.coverage(sp, int(naif))
            lo = sp.et2utc(sp_cov[0][0], "ISOC", 0)
            hi = sp.et2utc(sp_cov[-1][1], "ISOC", 0)
            print(f"  {name:9s} {len(sp_cov)} window(s)  {lo} .. {hi}")

    head("2. the ephemeris table")
    obs = tables.read_table(gdir / "observers.parquet")
    obs["t_obs"] = pd.to_datetime(obs["t_obs"], utc=True)
    wide = obs.pivot(index="t_obs", columns="observer",
                     values=["carr_lon", "carr_lat", "r_au"])
    wide.columns = [f"{x}_{OBS_KEY[y]}" for x, y in wide.columns]
    wide = wide.reset_index()
    print(f"  {len(wide)} frames, {wide.t_obs.min()} .. {wide.t_obs.max()}")
    for name, key in OBS_KEY.items():
        col = wide[f"carr_lon_{key}"]
        n = int(np.isfinite(col).sum())
        r = wide[f"r_au_{key}"]
        print(f"  {name:9s} {n:5d}/{len(wide)} positions   "
              f"r {np.nanmin(r):.4f} .. {np.nanmax(r):.4f} AU   "
              f"B0 {np.nanmin(wide[f'carr_lat_{key}']):+.2f} .. "
              f"{np.nanmax(wide[f'carr_lat_{key}']):+.2f} deg")
        if n < len(wide):
            last = wide.loc[np.isfinite(col), "t_obs"].max()
            print(f"            last position {last}  "
                  f"(config says contact lost {cfg.geometry['b_contact_lost']})")

    # A signed separation is only defined while |sep| < 180; STEREO-A's lead
    # passes 180 in the post-gap tail and reads as a large negative number
    # there.  Report the science window, where the convention is meaningful.
    sign = ephemeris.check_sign_convention(wide)
    era = cfg.raw["era"]["science"]
    in_sci = ((sign["t_obs"] >= pd.Timestamp(era["start"], tz="UTC"))
              & (sign["t_obs"] <= pd.Timestamp(era["end"], tz="UTC")))
    sub = sign[in_sci]
    for key, name in (("stereoa", "STEREO-A"), ("stereob", "STEREO-B")):
        sep = sub[f"sep_{key}_deg"]
        print(f"  {name} separation from sub-Earth: "
              f"{np.nanmin(sep):+.1f} .. {np.nanmax(sep):+.1f} deg, "
              f"sign holds on {int(sub[f'sign_ok_{key}'].sum())}/{len(sub)} "
              f"science frames")
    wrapped = int((~sign[~in_sci]["sign_ok_stereoa"]).sum())
    print(f"  (outside the science window STEREO-A's lead passes 180 deg and "
          f"wraps on {wrapped}/{int((~in_sci).sum())} frames)")

    head("3. defect D9")
    err = ephemeris.l0_closed_form_error(pd.DatetimeIndex(wide.t_obs))
    d = err.delta_deg.values
    ty = (pd.DatetimeIndex(wide.t_obs) - wide.t_obs.min()).total_seconds().values \
        / (365.25 * 86400)
    A = np.column_stack([np.ones_like(ty), np.cos(2 * np.pi * ty), np.sin(2 * np.pi * ty)])
    coef, *_ = np.linalg.lstsq(A, d, rcond=None)
    amp = float(np.hypot(coef[1], coef[2]))
    resid = float(np.std(d - A @ coef))
    print(f"  sunpy - closed form: mean {d.mean():+.3f}  std {d.std():.3f}  "
          f"range {d.min():+.3f} .. {d.max():+.3f} deg")
    print(f"  annual term amplitude {amp:.3f} deg, residual about it {resid:.3f} deg "
          f"({resid / amp:.2f} of the amplitude)")
    one = err[err.t_obs == pd.Timestamp("2012-03-01T00:06:15", tz="UTC")]
    if len(one):
        print(f"  at 2012-03-01 00:06:15  sunpy {float(one.l0_sunpy.iloc[0]):.2f}  "
              f"closed form {float(one.l0_closed_form.iloc[0]):.2f}  "
              f"delta {float(one.delta_deg.iloc[0]):+.2f}")

    head("4. the missing-observer wedges")
    cube = store.open_cube(cfg.path("cubes") / "euv304_harvest_0p4.zarr")
    for ts in WEDGES:
        t = pd.Timestamp(ts, tz="UTC")
        row = wide[wide.t_obs == t]
        if row.empty:
            continue
        st = states_for(row.iloc[0])
        frame = cube.euv304.sel(time=np.datetime64(ts)).values
        best = seams.fit_limb_cutoff(frame, st)[0]
        m0, m1 = best["measured_lon"]
        p0, p1 = best["predicted_lon"]
        print(f"  {ts[:16]}  missing {best['missing']:9s}  "
              f"cutoff {best['cutoff_deg']:5.1f} deg  J {best['jaccard']:.3f}")
        print(f"      measured  {m0:6.1f} -> {m1:6.1f}  "
              f"({best['measured_width_deg']:6.1f} deg)")
        print(f"      predicted {p0:6.1f} -> {p1:6.1f}  "
              f"({best['predicted_width_deg']:6.1f} deg)")
        print("      observers " + "  ".join(
            f"{k}={v[0]:.1f}" for k, v in st.items() if np.isfinite(v[0])))

    head("5. the geometry cube")
    gc = gdir / "geom_0p4.zarr"
    if gc.exists():
        g = store.open_cube(gc)
        size = sum(f.stat().st_size for f in gc.rglob("*") if f.is_file())
        print(f"  {gc.name}  {size / 1e9:.2f} GB  {dict(g.sizes)}")
        mid = len(wide) // 2
        w = g.winner.isel(time=mid).values
        counts = {emission.CODE_OBSERVER[c]: int((w == c).sum())
                  for c in np.unique(w)}
        print(f"  frame {mid} winner census: {counts}")
        nobody = float((w == emission.NOBODY).mean())
        print(f"  unseen fraction on that frame: {nobody * 100:.4f}%")
    else:
        print("  not built yet")

    head("6. the seams and the Carrington convention")
    sp_path = gdir / "seams.parquet"
    if sp_path.exists():
        s = tables.read_table(sp_path)
        s["t_obs"] = pd.to_datetime(s["t_obs"], utc=True)
        print(f"  {len(s)} frames sampled, {s.t_obs.min()} .. {s.t_obs.max()}")
        for rule in ("mu", "rho"):
            print(f"  rule {rule}: seam/control gradient ratio median "
                  f"{s[f'{rule}_ratio'].median():.3f} "
                  f"(p10 {s[f'{rule}_ratio'].quantile(.1):.3f}, "
                  f"p90 {s[f'{rule}_ratio'].quantile(.9):.3f})")
            res = s[f"{rule}_resid_mean"].values
            ty = (s.t_obs - s.t_obs.min()).dt.total_seconds().values / (365.25 * 86400)
            ok = np.isfinite(res)
            A = np.column_stack([np.ones(ok.sum()), np.cos(2 * np.pi * ty[ok]),
                                 np.sin(2 * np.pi * ty[ok])])
            cf, *_ = np.linalg.lstsq(A, res[ok], rcond=None)
            a2 = float(np.hypot(cf[1], cf[2]))
            # An amplitude without an uncertainty cannot exclude anything, and
            # excluding the closed-form convention is the whole point of this
            # measurement.  Propagate the fit covariance onto hypot(b, c).
            rr = res[ok] - A @ cf
            cov = rr.var(ddof=3) * np.linalg.inv(A.T @ A)
            b, cc = cf[1], cf[2]
            sig = float(np.sqrt((b * b * cov[1, 1] + cc * cc * cov[2, 2]
                                 + 2 * b * cc * cov[1, 2]) / (a2 * a2)))
            print(f"            residual mean {np.nanmean(res):+.3f} deg, "
                  f"std {np.nanstd(res):.3f}, annual amplitude "
                  f"{a2:.3f} +/- {sig:.3f} deg")
            print(f"            -> {a2 / sig:.1f} sigma from zero; a closed-form "
                  f"convention ({CLOSED_FORM_ANNUAL:.3f} deg) is excluded at "
                  f"{(CLOSED_FORM_ANNUAL - a2) / sig:.0f} sigma")
    else:
        print("  not measured yet")

    head("7. the PNG markers")
    mk = cfg.path("data_root") / "raw" / "png_markers" / "markers.parquet"
    if mk.exists():
        m = tables.read_table(mk)
        print(f"  {m.name.nunique()} frames, {len(m)} annotation components")
        print("  families: " + ", ".join(
            f"{k}={v}" for k, v in m.family.value_counts().items()))
    else:
        print("  not fetched yet")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
