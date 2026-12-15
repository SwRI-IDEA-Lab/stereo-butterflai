#!/usr/bin/env python
"""Every number in the W3 report, printed from the products.

If a number appears in ``docs/results/w3-photometric-conditioning.md`` it is
printed here or by ``verify_w3.py``, so the report can be checked against the
products rather than trusted.

    python pipelines/w3_report_numbers.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai import grid                                   # noqa: E402
from stereo_butterflai.config import (GEOMETRY_SECTIONS,             # noqa: E402
                                      INGEST_SECTIONS,
                                      PHOTOMETRY_SECTIONS,
                                      config_hash, load_config, section_hash)
from stereo_butterflai.geometry.emission import nearest_mu           # noqa: E402
from stereo_butterflai.io import store, tables                       # noqa: E402
from stereo_butterflai.photometry import decompose                   # noqa: E402
from stereo_butterflai.photometry import efficiency                 # noqa: E402
from stereo_butterflai.photometry.efficiency import EfficiencyModel  # noqa: E402

from _w3_common import (conditioned_cube_path, cube_path,            # noqa: E402
                        efficiency_path, photometry_dir, science_frames,
                        stack_path, work_hash, work_hash_q)
from condition_cube import observer_wide, states_of                  # noqa: E402

# The one published 304 A centre-to-limb coefficient: the AFT pipeline's
# I(mu) = I_c [1 + a (1 - mu)], a = 0.36.  Upton & Hathaway's AFT; quoted here
# only as the comparison point, not as a result of this work.
AFT_PUBLISHED_A = 0.36

# Scoping's m = 1..6 |FFT| on byte-scaled PNGs over a 50-day block, from
# research_notes/.../own_data_measurements.md section 5.  Reproduced, not
# relied on.
SCOPING_FFT = [4.4, 9.1, 24.4, 1.2, 0.8, 6.1]


def head(t: str) -> None:
    print(f"\n{t}\n" + "=" * len(t))


def main() -> int:
    cfg = load_config()
    pre = cfg.preregistered
    pdir = photometry_dir()

    head("0. hashes")
    print(f"  config_hash (whole file)  {config_hash(cfg.raw)}")
    print(f"  section  ingest           {section_hash(cfg.raw, INGEST_SECTIONS)}")
    print(f"  section  geometry         {section_hash(cfg.raw, GEOMETRY_SECTIONS)}")
    print(f"  section  photometry       {section_hash(cfg.raw, PHOTOMETRY_SECTIONS)}")

    head("1. the pre-registration, as committed before the gate ran")
    print(f"  threshold ladder          {list(pre.threshold_ladder)}")
    print(f"  min area (deg^2)          {list(pre.min_area_deg2)}")
    print(f"  gate_max_sigma            {pre.gate_max_sigma}")
    print(f"  eps_unit_at_mu            {pre.eps_unit_at_mu}")
    print(f"  clv_extrapolation         {pre.clv_extrapolation}")
    print(f"  mu_floor_robustness       {pre.mu_floor_robustness}")
    print(f"  winner_rule               {pre.winner_rule}")
    print(f"  low_signal_floor (DN/s)   {pre.low_signal_floor}")
    print(f"  tracer percentile         p{cfg.photometry['tracer_percentile']}"
          f"   variants p{cfg.photometry['tracer_variants']}")

    head("2. the stack (stage 1)")
    st = tables.read_table(stack_path())
    sci = science_frames(drop_flagged=False)
    clean = science_frames(drop_flagged=True)
    print(f"  science frames            {len(sci)}   "
          f"fitted on {len(clean)} (the 3 one-observer frames are excluded)")
    print(f"  cells                     {len(st)}   "
          f"in fit domain {int(st.in_fit_domain.sum())}")
    print(f"  mu covered                {st.mu_centre.min():.3f} "
          f"to {st.mu_centre.max():.3f}")
    print(f"  |lat| covered             {st.lat_centre.min():.1f} "
          f"to {st.lat_centre.max():.1f} deg")
    eq = st[(st.lat_centre < 15) & st.in_fit_domain]
    g = eq.groupby("mu_centre").p10.median()
    print(f"  equatorial tracer         {g.iloc[-1]:.3f} at mu={g.index[-1]:.3f}"
          f"  ->  {g.iloc[0]:.3f} at mu={g.index[0]:.3f}"
          f"   (ratio {g.iloc[0] / g.iloc[-1]:.3f})")

    head("2a. one frame against the stack (figure f02), mu in [0.25, 1]")
    sh = sorted((pdir / "clv_shards").glob("*.parquet"))
    sel = sh[::max(1, len(sh) // 40)]

    def band_curve(d, col):
        g = (d[(d.lat_centre < 15) & (d.n_pixels >= 200)]
             .groupby("mu_centre")[col].median())
        return g[g.index >= 0.25]

    print(f"  {'':<22}{'limb/centre ratio':>20}{'p16-p84':>16}"
          f"{'full range':>16}{'steps right':>13}")
    for col in ("p50", "p10"):
        r, st_steps = [], []
        for f in sel:
            g = band_curve(tables.read_table(f), col)
            if len(g) < 8:
                continue
            r.append(g.values[0] / g.values[-1])
            st_steps.append(float(np.mean(np.diff(g.values) < 0)))
        r = np.array(r)
        g = band_curve(st, col)
        print(f"  one frame, {col:<11}{np.median(r):>20.2f}"
              f"{np.quantile(r, .16):>8.2f}-{np.quantile(r, .84):<7.2f}"
              f"{r.min():>8.2f}-{r.max():<7.2f}{np.median(st_steps):>12.0%}")
        print(f"  the stack, {col:<11}{g.values[0] / g.values[-1]:>20.2f}"
              f"{'':>32}{np.mean(np.diff(g.values) < 0):>12.0%}")

    head("3. epsilon (stage 2)")
    model = EfficiencyModel.read(efficiency_path())
    emf = json.loads((efficiency_path().parent /
                      "efficiency.manifest.json").read_text())["params"]
    print(f"  family chosen             {model.model}   "
          f"(tolerance {cfg.photometry['model_select_tol']})")
    for k, v in emf["model_rms"].items():
        print(f"    {k:<6} rms {v:.5f}")
    print(f"  rms per band              "
          f"{np.min(model.rms):.5f} to {np.max(model.rms):.5f}"
          f"   over {int(np.sum(model.n_cells))} cells in "
          f"{len(model.lat_centres)} bands")
    print(f"  fit-domain edge per band  "
          f"{np.round(np.asarray(model.mu_fit_lo), 3).tolist()}")
    # The AFT comparison is read from a fit IN THE AFT FORM.  The chosen
    # model's first coefficient is the slope at disk centre -- a different
    # number, 0.317 at the equator here against a true 0.683 -- so
    # efficiency.aft_a refuses to be called on it.
    kw = dict(tracer=f"p{cfg.photometry['tracer_percentile']}",
              min_pixels=cfg.photometry["min_pixels_per_bin"],
              min_frames=cfg.photometry["min_frames_per_bin"])
    aft = efficiency.fit_efficiency(st, model="aft", **kw)
    print(f"  {'band':>9}{'eps(1.00)':>11}{'eps(0.40)':>11}{'eps(0.20)':>11}"
          f"{'a, AFT form':>13}{'slope at centre':>17}")
    for lc in model.lat_centres:
        e, _ = model.evaluate(np.array([1.0, 0.4, 0.2]),
                              np.full(3, lc))
        print(f"  |lat|{lc:4.1f}{e[0]:11.4f}{e[1]:11.3f}{e[2]:11.3f}"
              f"{efficiency.aft_a(aft, lc):+13.3f}"
              f"{efficiency.slope_at_disk_centre(model, lc):+17.3f}")
    a_eq, a_hi = efficiency.aft_a(aft, 2.5), efficiency.aft_a(aft, 57.5)
    print(f"  the one published value   a = {AFT_PUBLISHED_A} (AFT), against "
          f"{a_eq:.3f} measured here at the equator "
          f"and {a_hi:.3f} at |lat| 57.5")
    print(f"  ratio to the published a  {a_eq / AFT_PUBLISHED_A:.1f}x at the "
          f"equator, {a_hi / AFT_PUBLISHED_A:.1f}x at |lat| 57.5")
    e4 = [model.evaluate(np.array([0.4]), np.array([lc]))[0][0]
          for lc in (2.5, 57.5)]
    print(f"  a mu-only model would over-correct the poleward band by "
          f"{100 * (e4[0] / e4[1] - 1):.0f}%")
    print(f"  the AFT FORM fits this product poorly: rms "
          f"{np.mean(aft.rms):.5f} against {np.mean(model.rms):.5f} "
          f"for {model.model}; the published form is the comparison point, "
          f"not the model W3 uses.")

    # monotonicity and the normalisation convention, as assertions with numbers
    mu = np.linspace(0.05, 1.0, 200)
    bad = 0
    for lc in model.lat_centres:
        e, _ = model.evaluate(mu, np.full_like(mu, lc))
        if np.any(np.diff(e) > 1e-9):
            bad += 1
    print(f"  bands non-monotone        {bad} of {len(model.lat_centres)}")
    e1 = np.array([model.evaluate(np.array([1.0]), np.array([lc]))[0][0]
                   for lc in model.lat_centres])
    print(f"  max |eps(mu=1) - 1|       {np.max(np.abs(e1 - 1)):.3e}")

    head("4. inter-instrument offsets at disk centre (defect D5) -- NOT applied")
    po = pdir / "efficiency_per_observer.parquet"
    if po.exists():
        d = tables.read_table(po)
        for _, r in d.iterrows():
            a = r.get("a_equator_aft_form", float("nan"))
            print(f"  {r.observer:<10} {100 * r.offset_frac:+.2f}%"
                  f"   a(eq, AFT form) {a:+.3f}")
        spread = 100 * (d.offset_frac.max() - d.offset_frac.min())
        print(f"  spread                    {spread:.2f}%")
        print("  Measured because epsilon is fitted per observer; NOT applied:")
        print("  a per-observer multiplicative offset is itself an "
              "observer-locked m=3 term,")
        print("  which is the morphology the gate exists to test (decision D4).")

    head("5. does the CLV shape drift? (hazard H2 / defect D4)")
    pr = pdir / "efficiency_rotations.parquet"
    if pr.exists():
        d = tables.read_table(pr).dropna(subset=["eps_0p4_eq"])
        x = d.rotation.values - d.rotation.mean()
        y = d.eps_0p4_eq.values
        s, b = np.polyfit(x, y, 1)
        res = y - (s * x + b)
        se = np.sqrt((res ** 2).sum() / (len(x) - 2) / ((x - x.mean()) ** 2).sum())
        print(f"  rotations fitted          {len(d)}")
        print(f"  eps(mu=0.4)               {y.min():.3f} to {y.max():.3f}"
              f"   (median {np.median(y):.3f})")
        print(f"  trend                     {s:+.2e} per rotation,"
              f" {abs(s / se):.1f} sigma")
        print("  the LEVEL drifts (D4); the SHAPE does not, at this bound.")

    head("6. the conditioned cube (stage 3)")
    cp = conditioned_cube_path()
    mf = cp.parent / (cp.name.replace(".zarr", "") + ".manifest.json")
    mf = pdir / "conditioned.manifest.json"
    if mf.exists():
        m = json.loads(mf.read_text())
        q = m["params"]
        print(f"  frames written            {q['n_frames']}")
        print(f"  mu floor applied          {q['mu_floor_applied']}")
        print(f"  photometry section hash   {q['photometry_section_hash'][:16]}...")
    if cp.exists():
        c = store.open_cube(cp)
        fr = c.contrast.isel(time=[int(x) for x in
                                   clean.frame_index.iloc[::400]]).values
        ex = c.eps_extrapolated.isel(time=[int(x) for x in
                                          clean.frame_index.iloc[::400]]).values
        fin = np.isfinite(fr)
        print(f"  median contrast           {np.nanmedian(fr):.4f}")
        print(f"  eps held flat on          "
              f"{100 * (ex & fin).sum() / fin.sum():.2f}% of observed pixels")
        print(f"  size on disk              "
              f"{sum(f.stat().st_size for f in cp.rglob('*') if f.is_file()) / 1e9:.1f} GB")

    head("7. H1 in brightness space, before and after conditioning (stage 4)")
    bp = pdir / "h1_brightness.parquet"
    if bp.exists():
        b = tables.read_table(bp)
        mcols = [c for c in b.columns if c.startswith("m") and c[1:].isdigit()]
        mcols.sort(key=lambda c: int(c[1:]))
        print(f"  scoping, byte-scaled PNGs, 50-day block, m=1..6: {SCOPING_FFT}")
        print(f"  {'variant':<24}" + "".join(f"{c:>8}" for c in mcols))
        for _, r in b.iterrows():
            print(f"  {r.variant:<24}" + "".join(f"{r[c]:>8.2f}" for c in mcols))
        print()
        print(f"  {'variant':<24}{'rms_f':>9}{'rms_g':>9}"
              f"{'g/f':>9}{'residual':>10}")
        for _, r in b.iterrows():
            print(f"  {r.variant:<24}{r.rms_f:>9.4f}{r.rms_g:>9.4f}"
                  f"{r.ratio_g_over_f:>9.3f}{r.rms_residual:>10.4f}")
        print("  rms_f is the Carrington-fixed term, rms_g the observer-locked "
              "one; g/f is the\n  quantity scoping put at 44% on the PNGs.")
    else:
        print("  (stage 4 has not finished; rerun after test_h1.py)")

    head("8. THE GATE, in object space (stage 4, section 5c)")
    gp = pdir / "h1_gate.parquet"
    if gp.exists():
        g = tables.read_table(gp).sort_values(["variant", "rung", "min_area"])
        print(f"  criterion (pre-registered, committed before the gate ran):")
        print(f"    the observer-locked longitude modulation in stacked object")
        print(f"    counts must be <= {pre.gate_max_sigma} sigma of that "
              f"stack's Poisson floor")
        print(f"  {'variant':<22}{'rung':>5}{'area':>6}{'objects':>10}"
              f"{'frac_m3':>9}{'sigma_P':>9}{'sigma_emp':>11}  verdict")
        for _, r in g.iterrows():
            v = "PASS" if r.sigma_poisson <= pre.gate_max_sigma else "FAIL"
            print(f"  {r.variant:<22}{r.rung:>5.1f}{int(r.min_area):>6}"
                  f"{int(r.n_detections):>10}{r.frac_m:>9.3f}"
                  f"{r.sigma_poisson:>9.2f}{r.sigma_empirical:>11.2f}  {v}")
        n_pass = int((g.sigma_poisson <= pre.gate_max_sigma).sum())
        print(f"\n  {n_pass} of {len(g)} (variant, rung, area) cells pass")
        best = g.loc[g.sigma_poisson.idxmin()]
        print(f"  closest to passing: {best.variant} at {best.rung}x, "
              f"{int(best.min_area)} deg^2 -> {best.sigma_poisson:.2f} sigma")
        c = g[g.variant == "conditioned"]
        r0 = g[g.variant == "raw"]
        print(f"  conditioning CHANGED frac(m=3) from "
              f"{r0.frac_m.min():.3f}-{r0.frac_m.max():.3f} (raw) to "
              f"{c.frac_m.min():.3f}-{c.frac_m.max():.3f} (conditioned)")
        print("  VERDICT: " + ("Headline B proceeds at every rung"
                               if n_pass == len(g[g.variant == "conditioned"])
                               else "the pre-registered gate is NOT passed, in "
                                    "any field, at any rung"))
    else:
        print("  (stage 4 has not finished; rerun after test_h1.py)")

    head("8a. why: the centre-to-limb curve is BRIGHTNESS DEPENDENT")
    cb = pdir / "clv_by_percentile.parquet"
    if cb.exists():
        d = tables.read_table(cb)
        pcts = sorted(int(c[1:]) for c in d.columns
                      if c.startswith("p") and c[1:].isdigit())

        def ratio(g):
            g = g.sort_values("mu_centre")
            g = g[g.mu_centre >= 0.25]
            return {p: float(g[f"p{p}"].iloc[0] / g[f"p{p}"].iloc[-1])
                    for p in pcts}

        print(f"  limb/centre ratio over mu in [0.25, 1]")
        print(f"  {'band':<12}{'half':<9}" +
              "".join(f"{'p' + str(p):>9}" for p in pcts))
        for (band, half), gg in d.groupby(["band", "half"], sort=False):
            r = ratio(gg)
            print(f"  {band:<12}{half:<9}" +
                  "".join(f"{r[p]:>9.3f}" for p in pcts))
        eq = ratio(d[(d.band == "lat_lt_15") & (d.half == "all")])
        wide = ratio(d[(d.band == "lat_lt_50") & (d.half == "all")])
        print(f"\n  |lat| < 15: the quiet Sun (p10) brightens to the limb by "
              f"{eq[10]:.3f}x;\n              the brightest pixels (p99) do "
              f"not, at {eq[99]:.3f}x")
        print(f"  |lat| < 50: {wide[10]:.3f}x against {wide[99]:.3f}x -- a "
              f"sign reversal")
        print("  Epsilon is fitted on p10 and applied to every pixel, so an "
              "active region is\n  divided by a correction its own brightness "
              "level does not obey.  The ordering\n  p10 > p25 > p50 > p75 > "
              "p90 > p99 holds in both halves of the window and in\n  both "
              "latitude bands.")
    else:
        print("  (run pipelines/measure_clv_by_brightness.py)")

    head("9. the three one-observer frames (decision D2)")
    flag = sci[sci.frame_index.isin(
        set(sci.frame_index) - set(clean.frame_index))]
    for _, r in flag.iterrows():
        print(f"  {str(r.t_obs)[:19]}  frame {int(r.frame_index)}  "
              f"kept in the cube, wedge masked, excluded from the eps fit")

    head("10. what a mu floor would have cost (P5, decision D3)")
    wide = observer_wide()
    lon = grid.working_lon()
    b15 = np.abs(grid.working_lat()) <= 15
    rel, carr, per_year, n_cut = [], [], {}, 0
    mu_min_year: dict = {}
    for _, r in sci.iloc[::4].iterrows():
        row = wide[wide.t_obs == r.t_obs]
        if row.empty:
            continue
        mu = nearest_mu(states_of(row.iloc[0]))[b15]
        dead = ~(mu >= pre.mu_floor_robustness).any(axis=0)
        per_year.setdefault(r.t_obs.year, []).append(dead.mean())
        mu_min_year.setdefault(r.t_obs.year, []).append(float(np.nanmin(mu)))
        if not dead.any():
            continue
        n_cut += 1
        rel.append(grid.lon_delta(lon[dead],
                                  float(row["carr_lon|Earth"].iloc[0])) % 360.0)
        carr.append(lon[dead] % 360.0)

    def modes(x):
        h, _ = np.histogram(np.concatenate(x), bins=36, range=(0, 360))
        h = h / h.sum()
        f = np.abs(np.fft.rfft(h))
        return float(f[3] / f[0])

    print(f"  frames the floor would touch   {n_cut} of {len(sci.iloc[::4])} sampled")
    print("  worst-viewed longitude's mu, |lat| < 15, by year:")
    for y, v in sorted(mu_min_year.items()):
        print(f"    {y}   min {np.min(v):.3f}   max {np.max(v):.3f}")
    for y, v in sorted(per_year.items()):
        print(f"    {y}   {100 * np.mean(v):4.1f}% of the equatorial band cut")
    print(f"  m=3 amplitude / mean, observer frame   {modes(rel):.3f}")
    print(f"  m=3 amplitude / mean, Carrington frame {modes(carr):.3f}")
    print("  -> the cut is locked to the observers, so it rotates at the "
          "Carrington rate.  No hard floor is applied (D3).")

    # ================================================================== W3b
    head("11. W3b: the brightness-dependent efficiency")
    qmp = photometry_dir() / "efficiency_q_all.npz"
    if not qmp.exists():
        print("  (W3b has not been run)")
        return 0
    from stereo_butterflai.photometry import quantile_eps as qe
    mq = qe.QuantileEfficiency.read(qmp)
    print(f"  quantile ladder {[float(q) for q in mq.quantiles]}")
    print(f"  populated cells {int((mq.n_frames > 0).sum())} of "
          f"{mq.n_frames.size}")
    print("  a(lat, q), the AFT coefficient, at the equator and at |lat| 50-55:")
    print("    q      " + "  ".join(f"{q:>6g}" for q in mq.quantiles))
    for j, nm in ((0, "eq   "), (10, "50-55")):
        print(f"    {nm}  " + "  ".join(f"{v:+6.3f}" for v in mq.a[:, j]))
    print(f"  the equatorial coefficient REVERSES SIGN between q = "
          f"{mq.quantiles[0]:g} and q = {mq.quantiles[-1]:g}: "
          f"{mq.a[0, 0]:+.3f} -> {mq.a[-1, 0]:+.3f}")
    print(f"  isotonic movement {mq.monotone_movement:.3f}; "
          f"worst pixel reordering {mq.check_monotone():.2e}")
    for sp in ("even", "odd"):
        q2 = photometry_dir() / f"efficiency_q_{sp}.npz"
        if q2.exists():
            m2 = qe.QuantileEfficiency.read(q2)
            print(f"  split {sp:4s} (fitted on the {sp} Carrington rotations, "
                  f"applied to the other half): a(eq) {m2.a[0, 0]:+.3f} -> "
                  f"{m2.a[-1, 0]:+.3f} over q")
    qe_e = photometry_dir() / "efficiency_q_even.npz"
    qe_o = photometry_dir() / "efficiency_q_odd.npz"
    if qe_e.exists() and qe_o.exists():
        ae = qe.QuantileEfficiency.read(qe_e).a
        ao = qe.QuantileEfficiency.read(qe_o).a
        d = np.abs(ae - ao)
        print(f"  the two halves agree to {np.nanmax(d):.3f} worst-case and "
              f"{np.nanmedian(d):.4f} median over all (q, lat)")

    qinj = photometry_dir() / "efficiency_q_all_inj.npz"
    if qinj.exists():
        mi = qe.QuantileEfficiency.read(qinj)
        kc, _ = mq.filled_knots()
        ki, _ = mi.filled_knots()
        good = np.isfinite(kc) & np.isfinite(ki) & (kc > 0)
        rel = np.abs(ki[good] - kc[good]) / kc[good]
        print(f"  injecting the signal moves the measured knots by a median "
              f"{100 * np.median(rel):.3f}% (p99 {100 * np.percentile(rel, 99):.3f}%)")
        print(f"  and the equatorial coefficient from {mq.a[0, 0]:+.3f} to "
              f"{mi.a[0, 0]:+.3f} at q = {mq.quantiles[0]:g}, "
              f"{mq.a[-1, 0]:+.3f} to {mi.a[-1, 0]:+.3f} at "
              f"q = {mq.quantiles[-1]:g}")

    head("12. W3b: the gate, the recovery, and the joint verdict")
    gq = photometry_dir() / "h1q_gate.parquet"
    if not gq.exists():
        print("  (the W3b gate has not been run)")
        return 0
    g = pd.read_parquet(gq)
    print(f"  {'variant':24s} {'split':>14s} {'rung':>5s} {'area':>5s} "
          f"{'N':>7s} {'m3 frac':>8s} {'sigma_P':>8s} {'sigma_E':>8s} verdict")
    for _, r in g.iterrows():
        print(f"  {r.variant:24s} {r.split:>14s} {r.rung:5.1f} {r.min_area:5.0f} "
              f"{int(r.n_detections):7d} {100 * r.frac_m:7.2f}% "
              f"{r.sigma_poisson:8.2f} {r.sigma_empirical:8.2f} "
              f"{'PASS' if r.passes else 'FAIL'}")
    rq = photometry_dir() / "h1q_recovery.parquet"
    if rq.exists():
        rec = pd.read_parquet(rq)
        print(f"\n  signal recovery, excess within +-2 sigma of the injected "
              f"longitude, as a fraction of raw:")
        print(f"  {'variant':16s} {'rung':>5s} {'area':>5s} {'clean':>8s} "
              f"{'injected':>9s} {'excess':>8s} {'vs raw':>8s}")
        for _, r in rec.iterrows():
            print(f"  {r.variant:16s} {r.rung:5.1f} {r.min_area:5.0f} "
                  f"{r.n_clean:8.0f} {r.n_injected:9.0f} {r.excess:8.0f} "
                  f"{r.recovered_vs_raw:8.2f}")
    bq = photometry_dir() / "h1q_brightness.parquet"
    if bq.exists():
        b = pd.read_parquet(bq)
        for _, r in b.iterrows():
            print(f"\n  brightness space, {r.variant}: g/f amplitude "
                  f"{100 * r.ratio_g_over_f:.1f}% (ratio "
                  f"{r.ratio_g_over_f:.3f}), |FFT| m=1..8 "
                  + "  ".join(f"{r[f'm{k}']:.2f}" for k in range(1, 9)))
    man = photometry_dir() / "h1q.manifest.json"
    if man.exists():
        m = json.loads(man.read_text())
        inj = m["params"]["injection"]
        print(f"\n  the injected signal, as pre-registered: lon "
              f"{inj['lon_deg']:.1f} deg, sigma_lon {inj['sigma_lon_deg']:.1f} "
              f"deg, sigma_lat {inj['sigma_lat_deg']:.1f} deg, amplitude "
              f"{inj['amplitude']:.2f} of the frame's own quiet Sun")
        print(f"\n  VERDICT: {m['params']['verdict']}")

    head("13. W3 and W3b: what each stage actually processed")
    print("  frames carrying a ledger row under the stage's CURRENT work hash,")
    print("  which is the only count that means 'this product is up to date'.")
    # The ingest ledger lives beside the cube, not under data/photometry, and
    # keys on INGEST_SECTIONS.  It is printed here because the W3 report makes
    # a claim about it: that the re-ingest it once listed as outstanding ran.
    _cube = cube_path()
    ing = _cube.parent / (_cube.name + ".ingest_done.jsonl")
    if ing.exists():
        ih = section_hash(cfg.raw, INGEST_SECTIONS)
        n = ok = 0
        for line in ing.read_text().splitlines():
            try:
                row = json.loads(line)
            except ValueError:
                continue
            n += 1
            if row.get("ok") and row.get("work_hash") == ih:
                ok += 1
        print(f"  ingest           {ok} frames current  ({n} ledger rows, "
              f"hash {ih[:8]})")

    for stage, ledger, wh in (
            ("clv_stack      ", ".clv_done.jsonl", work_hash()),
            ("conditioned    ", ".condition_done.jsonl", work_hash()),
            ("h1 (W3 gate)   ", ".h1_done.jsonl", work_hash()),
            ("clv_quantiles  ", ".clvq_done.jsonl", work_hash_q()),
            ("clv_q injected ", ".clvq_inj_done.jsonl", work_hash_q()),
            ("h1q (W3b gate) ", ".h1q_done.jsonl", work_hash_q())):
        f = photometry_dir() / ledger
        if not f.exists():
            print(f"  {stage}  (no ledger)")
            continue
        n = ok = 0
        for line in f.read_text().splitlines():
            try:
                row = json.loads(line)
            except ValueError:
                continue            # a torn final line; the stage redoes it
            n += 1
            if row.get("ok") and row.get("work_hash") == wh:
                ok += 1
        print(f"  {stage}  {ok} frames current  ({n} ledger rows, "
              f"hash {wh[:8]})")
    # Wall times come from the run logs, not from a product, so they are
    # printed only when the log is still on disk and are labelled as such.
    logs = ROOT / "output/logs"
    if logs.exists():
        import re
        for name in ("w3_clvq_latest.log", "w3_clvq_inj_latest.log",
                     "w3_h1q_latest.log"):
            f = logs / name
            if not f.exists():
                continue
            m = re.findall(r"complete -- .*?, (\d+)s", f.read_text())
            if m:
                print(f"  {name}: {m[-1]}s wall (from the run log, "
                      f"not a product)")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
