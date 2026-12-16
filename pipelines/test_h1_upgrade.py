#!/usr/bin/env python
"""W4 stage 5: THE GATE, re-run on the adaptive detector -- and its promotion.

The baseline is the product of record (PI decision D1) and it is primary
because W3b's gate passed on it in five of six cells.  This stage implements
the ONE pre-registered alternative and scores it through the SAME criterion,
so W5 inherits a detector that was chosen rather than defaulted to.

THE PRE-REGISTERED PROMOTION RULE, committed in c6e18a3 before this pipeline
was first run (``preregistered.detection.upgrade.promote_if``):

    gate_cells >= 5 AND recovery >= signal_recovery_min

The upgrade becomes primary only if it passes the gate in AT LEAST as many
cells as the baseline's five, with signal recovery at or above 0.5 of the raw
field's everywhere.  Otherwise the baseline stays primary and the upgrade is
reported as a measured alternative.  Either outcome is a result.
``gate_max_sigma`` is NOT relaxed: it stays 1.0, as W3 first committed it.

WHAT THE UPGRADE CHANGES, AND WHAT IT DOES NOT.  ``threshold = mu + k*sigma``
of the field's own ``|lat| <= stat_band_deg`` band, per frame, instead of a
multiple of that band's median.  The morphology, the wrap handling, the
cos(lat)-weighted area floor and the object definition are
``detect/baseline.py``'s, called through its ``absolute`` path -- so any
difference in the gate is attributable to the threshold policy and to nothing
else.  See ``detect/adaptive.py`` for which published sentence each constant
comes from, and for the three places this reimplementation knowingly departs
from its source.

SIGMA IS A WIDTH, AND WIDTHS DRIFT.  A threshold built on sigma imports
whatever solar-cycle signature sigma carries.  This stage therefore records
``sigma_field`` for every frame and reports its drift explicitly rather than
leaving the reader to wonder; figure ``h07`` plots it.

    python pipelines/test_h1_upgrade.py --detach
    python pipelines/test_h1_upgrade.py --status
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai.config import load_config                           # noqa: E402
from stereo_butterflai.detect import adaptive, qc                          # noqa: E402
from stereo_butterflai.harvest import runner                               # noqa: E402
from stereo_butterflai.io import fits_map, store                           # noqa: E402
from stereo_butterflai.photometry import condition, gate                   # noqa: E402
from stereo_butterflai.photometry import quantile_eps as qe                # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402
from stereo_butterflai.runstate import append_ledger, read_ledger          # noqa: E402

from _w3_common import (atomic_write_table, cube_path, geometry_cube_path,  # noqa: E402
                        photometry_dir, quantile_model_path, science_frames,
                        sha256_of)
from _w4_common import (PREFIX, condq_cube_path, detect_dir,               # noqa: E402
                        work_hash_upgrade)
from condition_cube import observer_wide, states_of                        # noqa: E402
from condition_cube_q import _rotation_of, model_for                       # noqa: E402

STAGE = "upgrade"
LEDGER = ".upgrade_done.jsonl"

#: The four fields this stage detects on.  ``conditioned_q`` is what the gate
#: scores; ``raw`` is scored too, because a reader is entitled to know whether
#: the threshold policy alone moved H1.  The two ``_inj`` fields exist only for
#: signal recovery, whose denominator is the RAW field's excess -- so raw must
#: be detected under the SAME adaptive policy, not under the baseline's.
VARIANTS = ("conditioned_q", "raw", "conditioned_q_inj", "raw_inj")

#: TWO MOMENT POLICIES, AND ONLY ONE OF THEM DECIDES.
#:
#: ``plain`` is the PRE-REGISTERED statistic: the band's ordinary mean and
#: standard deviation.  It alone is scored against ``promote_if``.
#:
#: ``clipped`` is the statistic the published rule actually uses -- "the
#: iterative sigma-clipping method", arXiv:2609.00225 IV.1 -- and it is here
#: because the difference is not cosmetic: on this field sigma_clipped is
#: roughly 0.43 of sigma_plain, because the plain standard deviation counts the
#: active regions the threshold is trying to isolate.  Reporting only the
#: pre-registered number would let the report claim it had reimplemented a
#: published rule while running a materially different one.
#:
#: It is a DIAGNOSTIC and CANNOT promote.  This is the ``sigma_empirical``
#: precedent from W3, applied to the other side of the same gate: reported
#: alongside, never substituted.  A second statistic that could promote would
#: be a second bite at a pre-registered criterion.
POLICIES = {"plain": None, "clipped": 3.0}


def upg_dir() -> Path:
    d = detect_dir() / "upg_shards"
    d.mkdir(parents=True, exist_ok=True)
    return d


def _rows(field, ks, min_area, rotation, i, variant, band, policy, clip):
    """Adaptive detections for one field at every k.  Returns (rows, levels)."""
    from stereo_butterflai.detect import baseline
    rows, levels = [], {}
    for k in ks:
        lab, areas, level = adaptive.detect_adaptive(field, float(k), min_area,
                                                     lat_limit=band,
                                                     sigma_clip=clip)
        levels[float(k)] = float(level)
        if not areas:
            continue
        t = baseline.object_table(lab, areas)
        rows.append(pd.DataFrame({
            "frame_index": i, "rotation": rotation, "variant": variant,
            "policy": policy, "k": float(k), "lon": t["lon"], "lat": t["lat"],
            "area_deg2": t["area_deg2"]}))
    return rows, levels


def load_inj_models() -> dict:
    """W3b's ``a(lat, q)`` fitted ON THE INJECTED stack, read from disk.

    Re-fitting here would cost an hour and could not differ: the fit is a
    deterministic function of ``clv_quantiles_inj.parquet``, which W3b wrote
    and this stage does not touch.  The npz paths go into the manifest as
    input sha256s, which is the stronger statement.
    """
    return {s: qe.QuantileEfficiency.read(quantile_model_path(s + "_inj"))
            for s in ("all", "even", "odd")}


def main() -> int:                                              # noqa: C901
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--report-only", action="store_true")
    a = ap.parse_args()

    if a.status:
        return runner.print_status(STAGE)
    if a.detach and not runner.is_detached_child():
        runner.detach(STAGE, prefix=PREFIX,
                      status_cmd="python pipelines/test_h1_upgrade.py --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    cfg = load_config()
    pre, ph = cfg.preregistered, cfg.photometry
    up = pre.detection["upgrade"]
    sa = pre.second_attempt
    whash = work_hash_upgrade()
    ks = [float(k) for k in up["k_ladder"]]
    band = float(up["stat_band_deg"])
    floors = sorted(pre.min_area_deg2)
    nbins = int(ph["gate_lon_bins"])
    recov_min = float(sa["signal_recovery_min"])
    injection = sa["injection"]

    print("W4 stage 5: the gated upgrade")
    print(f"  model        {up['model']!r}   k ladder {ks}   "
          f"stat band |lat| <= {band:.0f} deg")
    print(f"  promote_if   {up['promote_if']!r}")
    print(f"  gate_max_sigma {pre.gate_max_sigma} (UNCHANGED from W3), "
          f"signal_recovery_min {recov_min}")
    print(f"  work hash    {whash[:16]}")
    print(f"  published k is 3 (arXiv:2609.00225 IV.1); 2.5 and 3.5 bracket it")
    print(f"  published min area ~120 MSH = {adaptive.msh_to_deg2(120):.2f} deg2, "
          f"BELOW both pre-registered floors {floors} -- not adopted\n")

    sci = science_frames()
    if a.limit:
        sci = sci.iloc[np.linspace(0, len(sci) - 1, a.limit).round().astype(int)]
    wide = observer_wide()
    l0_of = dict(zip(wide.t_obs, wide["carr_lon|Earth"]))

    cq_cube = store.open_cube(condq_cube_path("parity"))
    raw_cube = store.open_cube(cube_path())
    geom = store.open_cube(geometry_cube_path())
    models_inj = load_inj_models()
    blob = gate.injected_signal(injection)

    ledger = detect_dir() / LEDGER
    done = read_ledger(ledger, whash)
    todo = ([] if a.report_only
            else [r for _, r in sci.iterrows()
                  if str(int(r.frame_index)) not in done])
    print(f"{len(sci)} science frames, {len(done)} already done, "
          f"{len(todo)} to do", flush=True)

    if todo:
        with runner.Runner(STAGE, total=len(todo), prefix=PREFIX) as run:
            for n, r in enumerate(todo):
                if run.stopping:
                    break
                i = int(r.frame_index)
                try:
                    rot = _rotation_of(r)
                    qs = float(r.quiet_sun)
                    cq = cq_cube.contrast.isel(time=i).values.astype("float64")
                    rawf = raw_cube.euv304.isel(time=i).values
                    # HARD RULE 10 ON THE RAW FIELD ONLY.  mu and sigma are
                    # moments, so D15's near-zero finite wedge would drag them
                    # down exactly as it dragged W1's quiet-Sun median 25-34%
                    # low.  The conditioned field already CARRIES that NaN
                    # (hard rule 13) and must not be floored again (D16).
                    raw_m = fits_map._mask_low(rawf.astype("float64"))

                    if bool(r.one_observer):
                        row = wide[wide.t_obs == r.t_obs]
                        if row.empty:
                            raise ValueError("no ephemeris row for a flagged frame")
                        st = states_of(row.iloc[0])
                        mu, _w, info = condition.frame_geometry(
                            st, rawf, one_observer=True,
                            rule=pre.winner_rule)
                        mask = qc.wedge_mask(st, missing=info["missing"],
                                             cutoff_deg=info["cutoff_deg"])
                        cq, _ = qc.apply_wedge(cq, mask)
                        raw_m, _ = qc.apply_wedge(raw_m, mask)
                    else:
                        mu = geom.mu.isel(time=i).values

                    raw_i = rawf + blob * qs
                    cqi, _ = qe.conditioned_frame_q(
                        raw_i, mu, qs, model_for(models_inj, "parity", rot))
                    raw_i_m = fits_map._mask_low(raw_i.astype("float64"))
                    if bool(r.one_observer):
                        cqi, _ = qc.apply_wedge(cqi, mask)
                        raw_i_m, _ = qc.apply_wedge(raw_i_m, mask)

                    s_plain = adaptive.field_stats(cq, lat_limit=band)
                    s_clip = adaptive.field_stats(cq, lat_limit=band,
                                                  sigma_clip=3.0)

                    rows, lev = [], {}
                    for pol, clip in POLICIES.items():
                        for v, f in (("conditioned_q", cq), ("raw", raw_m),
                                     ("conditioned_q_inj", cqi),
                                     ("raw_inj", raw_i_m)):
                            rr, ll = _rows(f, ks, floors[0], rot, i, v, band,
                                           pol, clip)
                            rows += rr
                            lev[(v, pol)] = ll
                    df = (pd.concat(rows, ignore_index=True) if rows
                          else pd.DataFrame(columns=["frame_index", "rotation",
                                                     "variant", "policy", "k",
                                                     "lon", "lat", "area_deg2"]))
                    df["l0"] = float(l0_of[r.t_obs])
                    shard = upg_dir() / f"upg_{i:05d}.parquet"
                    atomic_write_table(df, shard)
                except Exception as exc:                        # noqa: BLE001
                    run.log(f"  frame {i} FAILED: {exc}")
                    append_ledger(ledger, {"ok": False, "path": str(i),
                                           "frame_index": i, "error": str(exc),
                                           "work_hash": whash})
                    run.progress(failed=1)
                    continue
                append_ledger(ledger, {
                    "ok": True, "path": str(i), "frame_index": i,
                    "t_obs": r.t_obs.isoformat(), "rotation": rot,
                    "shard": shard.name, "sha256": sha256_of(shard),
                    "n_objects": int(len(df)),
                    "mu_field": s_plain["mu"], "sigma_field": s_plain["sd"],
                    "n_band": s_plain["n"],
                    "mu_clipped": s_clip["mu"], "sigma_clipped": s_clip["sd"],
                    "n_clipped": s_clip["n_clipped"],
                    "level_k3": lev[("conditioned_q", "plain")].get(3.0, float("nan")),
                    "level_k3_clipped": lev[("conditioned_q", "clipped")].get(
                        3.0, float("nan")),
                    "quiet_sun": qs,
                    "work_hash": whash})
                run.progress(done=1)
                if n % 200 == 0:
                    run.log(f"  frame {i}  mu {s_plain['mu']:.4f}  "
                            f"sigma {s_plain['sd']:.4f}  "
                            f"level(k=3) {lev[('conditioned_q', 'plain')].get(3.0, float('nan')):.4f}  "
                            f"{len(df)} object rows")

    # ================================================================ report
    led = read_ledger(ledger, whash)
    if not led:
        raise SystemExit("no completed frames")
    keys = sorted(led, key=int)
    st = pd.DataFrame([led[k] for k in keys])
    st["t_obs"] = pd.to_datetime(st["t_obs"], utc=True)
    print(f"\naggregating {len(keys)} frames", flush=True)

    objs = []
    for k in keys:
        p = upg_dir() / led[k]["shard"]
        if p.exists() and sha256_of(p) == led[k]["sha256"]:
            objs.append(pd.read_parquet(p))
    cat = pd.concat(objs, ignore_index=True)
    cat["rel_lon"] = gate.observer_frame_longitude(cat.lon.to_numpy(),
                                                   cat.l0.to_numpy())

    # ---- sigma drift: the thing a sigma-based threshold can import ---------
    yr = (st.t_obs - st.t_obs.min()).dt.total_seconds() / (365.25 * 86400.0)
    sl_s = np.polyfit(yr, st.sigma_field, 1)[0]
    sl_m = np.polyfit(yr, st.mu_field, 1)[0]
    sl_q = np.polyfit(yr, st.quiet_sun, 1)[0]
    span = float(yr.max())
    print(f"\n--- SIGMA DRIFT over {span:.2f} yr "
          f"(a width-based threshold inherits whatever sigma does) ---")
    print(f"  mu_field     {st.mu_field.iloc[0]:.4f} -> {st.mu_field.iloc[-1]:.4f}"
          f"   slope {sl_m:+.5f}/yr   total {sl_m * span / st.mu_field.mean() * 100:+.1f}%")
    print(f"  sigma_field  {st.sigma_field.iloc[0]:.4f} -> "
          f"{st.sigma_field.iloc[-1]:.4f}"
          f"   slope {sl_s:+.5f}/yr   total "
          f"{sl_s * span / st.sigma_field.mean() * 100:+.1f}%")
    print(f"  quiet_sun    {st.quiet_sun.iloc[0]:.1f} -> {st.quiet_sun.iloc[-1]:.1f} DN/s"
          f"   slope {sl_q:+.2f}/yr   total "
          f"{sl_q * span / st.quiet_sun.mean() * 100:+.1f}%  (D4/H2, for scale)")
    print(f"  level(k=3)   median {st.level_k3.median():.4f}, range "
          f"{st.level_k3.min():.4f}-{st.level_k3.max():.4f}")
    print(f"  CLIPPED diagnostic (published rule uses iterative sigma-clipping;"
          f"\n    the PRE-REGISTERED statistic is the plain one above and it is "
          f"what decides):")
    print(f"    mu_clipped    median {st.mu_clipped.median():.4f}  "
          f"vs plain {st.mu_field.median():.4f}")
    print(f"    sigma_clipped median {st.sigma_clipped.median():.4f}  "
          f"vs plain {st.sigma_field.median():.4f}  "
          f"(ratio {st.sigma_clipped.median() / st.sigma_field.median():.3f})")
    print(f"    pixels rejected by the clip: median "
          f"{st.n_clipped.median() / st.n_band.median() * 100:.2f}% of the band")
    atomic_write_table(st.drop(columns=["qc_flags"], errors="ignore"),
                       detect_dir() / "upgrade_frame_stats.parquet")

    # ---- object space: THE GATE, unchanged criterion ----------------------
    print(f"\n--- THE GATE on the ADAPTIVE detector: {len(cat)} detections, "
          f"gate_max_sigma = {pre.gate_max_sigma} (pre-registered, unchanged) ---")
    res = []
    for pol in POLICIES:
        for v in ("conditioned_q", "raw"):
            for k in ks:
                for fl in floors:
                    s = cat[(cat.variant == v) & (cat.policy == pol)
                            & (cat.k == k) & (cat.area_deg2 >= fl)]
                    if len(s) < 50:
                        continue
                    counts, _ = gate.profile_by_rotation(
                        s.rel_lon.to_numpy(), s.rotation.to_numpy(), nbins)
                    g = gate.gate_statistic(counts, mode=3)
                    g.update(variant=v, policy=pol, k=k, min_area=fl,
                             detector="adaptive",
                             decides=bool(pol == "plain"),
                             passes=bool(g["sigma_poisson"] <= pre.gate_max_sigma))
                    res.append(g)
    gdf = pd.DataFrame(res)
    atomic_write_table(gdf, detect_dir() / "upgrade_gate.parquet")
    print(f"  {'variant':16s} {'policy':>8s} {'k':>5s} {'area':>5s} {'N':>8s} "
          f"{'m3 frac':>8s} {'sigma_P':>8s} {'sigma_E':>8s}  verdict")
    for _, r in gdf.iterrows():
        print(f"  {r.variant:16s} {r.policy:>8s} {r.k:5.1f} {r.min_area:5.0f} "
              f"{int(r.n_detections):8d} {r.frac_m * 100:7.2f}% "
              f"{r.sigma_poisson:8.2f} {r.sigma_empirical:8.2f}  "
              f"{'PASS' if r.passes else 'FAIL'}"
              f"{'' if r.decides else '   (diagnostic, cannot promote)'}")

    # ---- signal recovery, same injected blob, same floor ------------------
    lonc = (np.arange(nbins) + 0.5) * 360.0 / nbins
    pairs = {"raw": "raw_inj", "conditioned_q": "conditioned_q_inj"}
    print(f"\n--- SIGNAL RECOVERY: a Carrington-fixed signal at "
          f"{injection['lon_deg']} deg, amplitude {injection['amplitude']} "
          f"of the quiet Sun ---")
    print(f"  {'variant':16s} {'policy':>8s} {'k':>5s} {'area':>5s} "
          f"{'clean':>8s} {'injected':>9s} {'excess':>8s} {'vs raw':>8s}")
    rec = []
    for pol in POLICIES:
        for k in ks:
            for fl in floors:
                def _counts(v, _pol=pol, _k=k, _fl=fl):
                    s = cat[(cat.variant == v) & (cat.policy == _pol)
                            & (cat.k == _k) & (cat.area_deg2 >= _fl)]
                    h, _ = np.histogram(s.lon.to_numpy() % 360.0, bins=nbins,
                                        range=(0.0, 360.0))
                    return h.astype(float)
                ex = {b: gate.signal_recovery(_counts(j), _counts(b), lonc,
                                              injection)
                      for b, j in pairs.items()}
                for b in pairs:
                    frac = (ex[b]["excess"] / ex["raw"]["excess"]
                            if ex["raw"]["excess"] > 0 else np.nan)
                    rec.append({"variant": b, "policy": pol, "k": float(k),
                                "min_area": float(fl),
                                "n_clean": ex[b]["n_reference"],
                                "n_injected": ex[b]["n_injected"],
                                "excess": ex[b]["excess"],
                                "recovered_vs_raw": frac,
                                "decides": bool(pol == "plain"),
                                "passes": bool(np.isfinite(frac)
                                               and frac >= recov_min)})
                    print(f"  {b:16s} {pol:>8s} {k:5.1f} {fl:5.0f} "
                          f"{ex[b]['n_reference']:8.0f} "
                          f"{ex[b]['n_injected']:9.0f} {ex[b]['excess']:8.0f} "
                          + ("    ----" if b == "raw" else f"{frac:8.2f}"))
    rdf = pd.DataFrame(rec)
    atomic_write_table(rdf, detect_dir() / "upgrade_recovery.parquet")

    # ---- THE PRE-REGISTERED PROMOTION DECISION ----------------------------
    # PROMOTION IS DECIDED ON THE PRE-REGISTERED POLICY ALONE.
    g_u = gdf[(gdf.variant == "conditioned_q") & (gdf.policy == "plain")]
    r_u = rdf[(rdf.variant == "conditioned_q") & (rdf.policy == "plain")]
    g_c = gdf[(gdf.variant == "conditioned_q") & (gdf.policy == "clipped")]
    r_c = rdf[(rdf.variant == "conditioned_q") & (rdf.policy == "clipped")]
    n_pass = int(g_u.passes.sum())
    rec_ok = bool(r_u.passes.all())
    rec_min = float(r_u.recovered_vs_raw.min()) if len(r_u) else float("nan")

    # The baseline's own score, read from W3b's product rather than restated.
    base_path = photometry_dir() / "h1q_gate.parquet"
    base_n, base_tot = None, None
    if base_path.exists():
        b = pd.read_parquet(base_path)
        b = b[(b.variant == "conditioned_q") & (b.get("split", "all") == "all")]
        base_n, base_tot = int(b.passes.sum()), int(len(b))

    promote = bool(n_pass >= 5 and rec_ok)
    print(f"\n  PRE-REGISTERED PROMOTION RULE: {up['promote_if']}")
    print(f"    upgrade gate    : {n_pass}/{len(g_u)} cells within "
          f"{pre.gate_max_sigma} sigma  (best {g_u.sigma_poisson.min():.2f}, "
          f"worst {g_u.sigma_poisson.max():.2f})")
    if base_n is not None:
        print(f"    baseline gate   : {base_n}/{base_tot} cells "
              f"(W3b's own h1q_gate.parquet, not restated here)")
    print(f"    upgrade recovery: {int(r_u.passes.sum())}/{len(r_u)} cells at or "
          f"above {recov_min} of raw  (worst {rec_min:.2f})")
    if len(g_c):
        print(f"    [diagnostic] the SAME rule with the published iterative "
              f"sigma-clip: gate {int(g_c.passes.sum())}/{len(g_c)}, "
              f"recovery {int(r_c.passes.sum())}/{len(r_c)}"
              f"  -- reported, NOT substituted: the pre-registration names "
              f"plain moments and plain moments decide.")
    if not g_u.passes.all():
        print("    gate failing cells: " + ", ".join(
            f"k={r.k}/{r.min_area:.0f}deg2 at {r.sigma_poisson:.2f}s"
            for _, r in g_u[~g_u.passes].iterrows()))
    verdict = ("PROMOTE: the adaptive detector becomes primary"
               if promote else
               "NOT PROMOTED: the baseline stays primary and the adaptive "
               "detector is reported as a measured alternative")
    print(f"\n  VERDICT: {verdict}")
    print("    The rule was committed before the run, so neither outcome is a "
          "choice made afterwards.")

    write_manifest(detect_dir() / "upgrade.manifest.json", build_manifest(
        step="W4",
        inputs=[condq_cube_path("parity"), cube_path(), geometry_cube_path(),
                quantile_model_path("even_inj"), quantile_model_path("odd_inj")],
        outputs=[detect_dir() / "upgrade_gate.parquet",
                 detect_dir() / "upgrade_recovery.parquet",
                 detect_dir() / "upgrade_frame_stats.parquet"],
        params={"upgrade_section_hash": whash, "n_frames": len(keys),
                "detector": "adaptive", "model": up["model"],
                "k_ladder": ks, "stat_band_deg": band,
                "gate_max_sigma": pre.gate_max_sigma,
                "signal_recovery_min": recov_min,
                "promote_if": up["promote_if"],
                "moment_policy_preregistered": "plain",
                "gate_cells_passed": n_pass, "gate_cells_total": int(len(g_u)),
                "gate_cells_passed_clipped_diagnostic": int(g_c.passes.sum()),
                "recovery_cells_passed_clipped_diagnostic": int(r_c.passes.sum()),
                "baseline_gate_cells_passed": base_n,
                "recovery_min": rec_min, "promoted": promote,
                "verdict": verdict,
                "source": "threshold form from arXiv:2609.00225 section IV.1 "
                          "(Jha et al., accepted ApJS), k=3 published for EUV "
                          "304 A; 2.5 and 3.5 are this project's bracket. NOT "
                          "Hamada et al. 2024, which thresholds on a bimodal "
                          "split and states no k (defect D24). Single-channel "
                          "reimplementation of one published rule, on a "
                          "different product, with plain rather than "
                          "sigma-clipped moments as pre-registered."}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
