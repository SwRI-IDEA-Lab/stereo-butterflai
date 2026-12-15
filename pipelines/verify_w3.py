#!/usr/bin/env python
"""Cross-check the W3 products against things W3 did not write.

A product that only agrees with itself has not been checked.  Every test here
compares an epsilon, a conditioned frame or a gate number against an
independent source: the published literature, W2's seam and wedge
measurements, the raw cube, or a recomputation from the model alone.

    python pipelines/verify_w3.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai import grid                                         # noqa: E402
from stereo_butterflai.config import load_config                          # noqa: E402
from stereo_butterflai.geometry import seams                              # noqa: E402
from stereo_butterflai.io import store                                    # noqa: E402
from stereo_butterflai.photometry import condition, efficiency            # noqa: E402
from stereo_butterflai.photometry.efficiency import EfficiencyModel       # noqa: E402

from _w3_common import (conditioned_cube_path, cube_path, efficiency_path,  # noqa: E402
                        geometry_cube_path, photometry_dir, science_frames,
                        stack_path)
from condition_cube import observer_wide, states_of                        # noqa: E402

AFT_A = 0.36
OK, BAD = [], []

# Everything this script prints, kept so check 9 can confirm the report quotes
# nothing that no committed script produces.  The report's own banner promises
# "printed by w3_report_numbers.py OR verify_w3.py", so both count.
SAID: list = []

# Values the report quotes that are HISTORY, not current measurements: each
# records a defect that is now fixed, so no current product can reproduce it.
# They are listed here, with the defect, rather than silently exempted.
HISTORICAL = {
    "0.874": "the unconstrained cubic's minimum epsilon, before NNLS (D18 era, report 3)",
    "3.5": "the spurious drift sigma from a polynomial coefficient (D19)",
    "0.043": "the raw profile rms in the run that exposed D16",
    "0.32": "the conditioned profile rms with the DN/s floor wrongly applied (D16)",
    "284": "a channel name (195/284), not a measurement",
    "2.0": "the effective rung when a literal 1.0 reference was used (D17)",
}


def say(*a) -> None:
    """print, and remember, so check 9 can see what was printed."""
    line = " ".join(str(x) for x in a)
    SAID.append(line)
    print(line)


def check(name: str, cond: bool, detail: str = "") -> None:
    (OK if cond else BAD).append(name)
    say(f"  [{'ok ' if cond else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))


def main() -> int:
    cfg = load_config()
    pre = cfg.preregistered
    model = EfficiencyModel.read(efficiency_path())
    stack = pd.read_parquet(stack_path())
    sci = science_frames()
    cube = store.open_cube(cube_path())
    cond_cube = store.open_cube(conditioned_cube_path())
    geom = store.open_cube(geometry_cube_path())
    rng = np.random.default_rng(20261215)

    say("=== 1. epsilon against the one published number ===")
    # The AFT form is I(mu) = I_c [1 + a (1 - mu)] with a = 0.36, for 304 A.
    # Compared against a model fitted IN THAT FORM, never against a
    # higher-order model's first coefficient.
    aft = efficiency.fit_efficiency(
        stack, model="aft", tracer=f"p{int(cfg.photometry['tracer_percentile'])}",
        min_frames=int(cfg.photometry["min_frames_per_bin"]),
        min_pixels=int(cfg.photometry["min_pixels_per_bin"]))
    a_eq = efficiency.aft_a(aft, 2.5)
    say(f"  published a = {AFT_A:.2f};  measured (AFT form, |lat|<5) = {a_eq:.3f} "
          f"-> {a_eq / AFT_A:.2f}x")
    check("epsilon is a limb BRIGHTENING (a > 0), as 304 A should be", a_eq > 0)
    check("the published a=0.36 is not reproduced by this product",
          abs(a_eq - AFT_A) > 0.15,
          f"|{a_eq:.3f} - 0.36| = {abs(a_eq - AFT_A):.3f}")
    check("the AFT FORM fits worse than the chosen model",
          np.mean(aft.rms) > np.mean(model.rms),
          f"rms {np.mean(aft.rms):.4f} vs {np.mean(model.rms):.4f}")

    say("\n=== 2. epsilon is monotone, >= 1, and unit at disk centre ===")
    worst = 0.0
    for i, lc in enumerate(model.lat_centres):
        g = np.linspace(0.0, 1.0, 400)
        e, _ = model.evaluate(g, np.full_like(g, lc))
        worst = max(worst, float(np.max(np.diff(e))))
    check("epsilon monotone (never brighter toward disk centre)", worst <= 1e-12,
          f"max positive d(eps)/d(mu step) = {worst:.2e}")
    check("epsilon >= 1 everywhere",
          all(model.evaluate(np.linspace(0, 1, 200), np.full(200, lc))[0].min()
              >= 1.0 - 1e-9 for lc in model.lat_centres))
    check("epsilon(mu=1) == 1 exactly on every band",
          all(model.evaluate(np.array([1.0]), np.array([lc]))[0][0] == 1.0
              for lc in model.lat_centres))
    check("preregistered.eps_unit_at_mu is 1.0", pre.eps_unit_at_mu == 1.0)

    say("\n=== 3. epsilon against W2's wedge frames (data the fit excluded) ===")
    # The compositor stopped using data beyond a per-frame limb cutoff.  Those
    # cutoffs were measured in W2 from the three one-observer frames, which the
    # epsilon fit excludes -- so they are an independent reference.
    wide = observer_wide()
    for _, r in sci[sci.one_observer].iterrows():
        row = wide[wide.t_obs == r.t_obs]
        fr = cube.euv304.isel(time=int(r.frame_index)).values
        cand = seams.fit_limb_cutoff(fr, states_of(row.iloc[0]))[0]
        mu_cut = float(np.cos(np.radians(cand["cutoff_deg"])))
        in_domain = mu_cut >= model.mu_fit_lo.min()
        check(f"{r.t_obs.date()}: cutoff {cand['cutoff_deg']:.1f} deg "
              f"(mu {mu_cut:.3f}) lies inside the fitted epsilon domain",
              in_domain, f"missing={cand['missing']}, jaccard={cand['jaccard']:.3f}")

    say("\n=== 4. the conditioned cube is bitwise the function that defines it ===")
    picks = rng.choice(sci.frame_index.to_numpy(), size=12, replace=False)
    worst_bits = 0
    for i in picks:
        r = sci[sci.frame_index == i].iloc[0]
        fr = cube.euv304.isel(time=int(i)).values
        if bool(r.one_observer):
            row = wide[wide.t_obs == r.t_obs]
            mu, _w, _info = condition.frame_geometry(
                states_of(row.iloc[0]), fr, one_observer=True,
                rule=pre.winner_rule)
        else:
            mu = geom.mu.isel(time=int(i)).values
        c, extrap = condition.conditioned_frame(fr, mu, float(r.quiet_sun), model)
        stored = cond_cube.contrast.isel(time=int(i)).values
        stored_x = cond_cube.eps_extrapolated.isel(time=int(i)).values
        same = np.array_equal(c, stored, equal_nan=True)
        worst_bits += (not same) + (not np.array_equal(extrap, stored_x))
    check("12 sampled frames are bitwise equal to conditioned_frame()",
          worst_bits == 0, f"{worst_bits} mismatches")

    say("\n=== 5. coverage carried into the conditioned cube has not drifted ===")
    drift = sum(not np.array_equal(cube.coverage.isel(time=int(i)).values,
                                   cond_cube.coverage.isel(time=int(i)).values)
                for i in picks[:6])
    check("coverage matches the data cube on 6 sampled frames", drift == 0)

    say("\n=== 6. conditioning flattens the emission-angle dependence ===")
    # The point of epsilon, measured on frames rather than on the stack it was
    # fitted to: the quiet Sun's brightness should stop depending on mu.
    ratios_raw, ratios_con = [], []
    band = np.abs(grid.working_lat()) <= 45
    for i in rng.choice(sci.frame_index.to_numpy(), size=25, replace=False):
        mu = geom.mu.isel(time=int(i)).values[band]
        raw = cube.euv304.isel(time=int(i)).values[band]
        con = cond_cube.contrast.isel(time=int(i)).values[band]
        ok = np.isfinite(mu) & np.isfinite(raw) & np.isfinite(con) & (mu > 0.35)
        lo, hi = ok & (mu < 0.5), ok & (mu > 0.85)
        if lo.sum() < 500 or hi.sum() < 500:
            continue
        ratios_raw.append(np.percentile(raw[lo], 10) / np.percentile(raw[hi], 10))
        ratios_con.append(np.percentile(con[lo], 10) / np.percentile(con[hi], 10))
    rr, rc = float(np.median(ratios_raw)), float(np.median(ratios_con))
    say(f"  quiet-Sun limb/centre ratio: raw {rr:.3f} -> conditioned {rc:.3f}")
    check("conditioning moves the limb/centre ratio toward 1",
          abs(rc - 1.0) < abs(rr - 1.0), f"{abs(rr - 1):.3f} -> {abs(rc - 1):.3f}")

    say("\n=== 7. the gate, recomputed and stress-tested ===")
    gp = photometry_dir() / "h1_gate.parquet"
    if not gp.exists():
        say("  (gate not yet run -- skipping)")
    else:
        g = pd.read_parquet(gp)
        prim = g[g.variant == "conditioned"]
        raw = g[g.variant == "raw"]
        check("the gate was scored at every rung and area floor",
              len(prim) == len(pre.threshold_ladder) * len(pre.min_area_deg2),
              f"{len(prim)} cells")
        check("gate_max_sigma is the pre-registered value and was not edited",
              pre.gate_max_sigma == 1.0, f"{pre.gate_max_sigma}")
        say(f"  conditioned: max sigma_poisson {prim.sigma_poisson.max():.2f}, "
              f"verdict {'PASS' if prim.passes.all() else 'not all pass'}")
        say(f"  raw:         max sigma_poisson {raw.sigma_poisson.max():.2f}")
        # This was written as an assertion that conditioning helps.  It does
        # not, and the measurement refuted the assumption rather than
        # uncovering a defect -- so what is checked now is the MECHANISM that
        # explains it, against data the epsilon fit never saw.  The direction
        # itself is reported as a finding, not asserted either way.
        say(f"  FINDING: conditioning makes the object-space systematic "
            f"WORSE: m=3 fraction {raw.frac_m.mean() * 100:.2f}% (raw) -> "
            f"{prim.frac_m.mean() * 100:.2f}% (conditioned)")
        check("the gate verdict is unanimous, so it does not hinge on one "
              "operating point",
              (not g.passes.any()) or g.passes.all(),
              f"{int(g.passes.sum())} of {len(g)} cells pass")

        cb = photometry_dir() / "clv_by_percentile.parquet"
        if not cb.exists():
            say("  (run pipelines/measure_clv_by_brightness.py for the "
                "mechanism check)")
        else:
            d = pd.read_parquet(cb)

            def ratio(band, half, pc):
                q = d[(d.band == band) & (d.half == half)].sort_values("mu_centre")
                q = q[q.mu_centre >= 0.25]
                return float(q[f"p{pc}"].iloc[0] / q[f"p{pc}"].iloc[-1])

            pcts = sorted(int(c[1:]) for c in d.columns
                          if c.startswith("p") and c[1:].isdigit())
            bad = []
            for band in ("lat_lt_15", "lat_lt_50"):
                for half in ("all", "first", "second"):
                    r = [ratio(band, half, pc) for pc in pcts]
                    if any(b > a + 1e-9 for a, b in zip(r, r[1:])):
                        bad.append(f"{band}/{half}")
            say(f"  limb/centre ratio at |lat|<15: p10 {ratio('lat_lt_15', 'all', 10):.3f}"
                f" -> p99 {ratio('lat_lt_15', 'all', 99):.3f}")
            say(f"  limb/centre ratio at |lat|<50: p10 {ratio('lat_lt_50', 'all', 10):.3f}"
                f" -> p99 {ratio('lat_lt_50', 'all', 99):.3f}")
            check("the centre-to-limb ratio falls monotonically with "
                  "brightness percentile, in every band and both halves of "
                  "the window", not bad,
                  f"violated in {bad}" if bad else "6 of 6 subsets")
            check("and the brightest pixels do NOT brighten toward the limb, "
                  "which is why a quiet-Sun epsilon over-corrects them",
                  ratio("lat_lt_50", "all", 99) < 1.0,
                  f"p99 ratio {ratio('lat_lt_50', 'all', 99):.3f} at |lat|<50")
        fl = g[g.variant == "conditioned_mufloor"]
        if len(fl):
            say(f"  mu-floor robustness variant: max sigma_poisson "
                  f"{fl.sigma_poisson.max():.2f} "
                  f"({'all pass' if fl.passes.all() else 'some fail'})")

    say("\n=== 8. the mu floor really is a rotating three-lobed aperture ===")
    # The reason the floor is NOT primary, as a number rather than an
    # assertion.  Computed from the EPHEMERIS, not the cube, so it can pool
    # over enough frames to average the Carrington frame properly: with only a
    # couple of hundred frames the Carrington-frame residual is still ~0.13
    # and the test would fail on its own sampling rather than on the physics.
    from stereo_butterflai.geometry.emission import nearest_mu
    lon = grid.working_lon()
    b15 = np.abs(grid.working_lat()) <= 15
    carr, rel = [], []
    sub = sci.iloc[::4]
    for _, r in sub.iterrows():
        row = wide[wide.t_obs == r.t_obs]
        if row.empty:
            continue
        mu = nearest_mu(states_of(row.iloc[0]))[b15]
        dead = ~(mu >= pre.mu_floor_robustness).any(axis=0)
        if not dead.any():
            continue
        l0 = float(row["carr_lon|Earth"].iloc[0])
        carr.append(lon[dead])
        rel.append(grid.lon_delta(lon[dead], l0) % 360.0)
    if carr:
        def m3(x):
            h, _ = np.histogram(np.concatenate(x) % 360, bins=36, range=(0, 360))
            h = h / h.sum()
            return float(np.abs(np.fft.rfft(h))[3] / np.abs(np.fft.rfft(h))[0])
        pc, pr = m3(carr), m3(rel)
        n_masked = len(carr)
        say(f"  pooled over {n_masked} science frames that the floor would mask")
        say(f"  masked-longitude m=3 power: Carrington frame {pc:.3f}, "
              f"observer frame {pr:.3f}")
        check("the floor's mask is three-lobed in the OBSERVER frame, which "
              "rotates at the Carrington rate", pr > 0.3,
              f"m=3 power {pr:.3f}")
        check("and near-uniform in the Carrington frame once pooled over the "
              "window", pc < 0.05, f"m=3 power {pc:.3f}")

    # --- 9. the report quotes nothing a committed script does not print ----
    say("\n=== 9. every bolded number in the report is printed by a script ===")
    # Both W3 reports are scanned.  The W3b report quotes numbers that only
    # verify_w3b.py prints (the cross-checks against data the fit never saw),
    # so that script's output is part of the corpus too -- otherwise adding a
    # report would quietly weaken the check it is supposed to pass.
    import re
    import subprocess
    reports = [ROOT / "docs/results/w3-photometric-conditioning.md",
               ROOT / "docs/results/w3b-brightness-dependent-gate.md"]
    sources = [ROOT / "pipelines/w3_report_numbers.py",
               ROOT / "pipelines/verify_w3b.py"]
    present = [r for r in reports if r.exists()]
    if not present:
        say("  (no W3 report exists yet)")
    else:
        out = "\n".join(SAID)
        for src in sources:
            if src.exists():
                out += subprocess.run([sys.executable, str(src)],
                                      capture_output=True, text=True).stdout
        for rep in present:
            # Bolded numerics are the report's claims; prose numbers that are
            # not claims (section numbers, counts of figures) are not bolded.
            text = re.sub(r"\d{4}-\d{2}-\d{2}", " ", rep.read_text())
            quoted = set()
            # Non-greedy with DOTALL, never [^*]+ -- see verify_w4
            # check 13: a lone italic asterisk makes that class re-sync and
            # silently drop every bolded number after it.
            for m in re.finditer(r"\*\*(.+?)\*\*", text, re.S):
                for t in re.findall(r"\d+\.\d+|\d{3,}", m.group(1)):
                    quoted.add(t)
            missing = sorted(t for t in quoted
                             if t not in out and t not in HISTORICAL)
            say(f"  {rep.name}: {len(quoted)} distinct bolded numbers; "
                f"{len(quoted) - len(missing)} found in the scripts' output")
            if missing:
                say(f"    not printed: {missing}")
            check(f"every bolded number in {rep.name} is printed by a "
                  "committed script", not missing,
                  f"{len(missing)} missing" if missing else "")
        say(f"  {len(HISTORICAL)} further values are history, not current "
              f"measurements, and are listed with their defect in this script")

    say(f"\n{len(OK)} checks passed, {len(BAD)} failed")
    if BAD:
        for b in BAD:
            say(f"  FAILED: {b}")
    return 1 if BAD else 0


if __name__ == "__main__":
    raise SystemExit(main())
