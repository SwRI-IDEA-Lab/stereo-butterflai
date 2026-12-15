#!/usr/bin/env python
"""W3b: THE GATE, SECOND ATTEMPT -- with a brightness-dependent efficiency.

W3 ran the gate and it failed in 18 of 18 cells, and W3 measured why: defect
D20.  The 304 A centre-to-limb curve depends on brightness and reverses sign --
the limb/centre ratio runs 1.496 at the quiet-Sun p10 to 0.881 at the p99 of
active-region cores.  ``epsilon`` was fitted on the quiet Sun and applied to
every pixel, so conditioning OVER-CORRECTED active regions and made the
object-space systematic worse at every rung even while it improved
brightness-space statistics.

This is the pre-registered second attempt (``preregistered.second_attempt``,
committed in 2fb2eeb BEFORE this pipeline was first run, so the config hash is
the evidence that the criteria were not chosen after seeing the answer):

    eps(mu, lat, q) = 1 + a(lat, q) * (1 - mu)

one AFT coefficient per brightness quantile, read off the pixel's own
(mu, |lat|) cell.  It is deliberately NOT full quantile mapping: a monotone
map that forces every cell's whole distribution onto a common one would flatten
the observer-locked term BY CONSTRUCTION and would pass the gate while proving
nothing.

TWO THINGS MUST BOTH BE TRUE, and the second is why the first is not enough:

1.  **The gate** -- the observer-locked modulation in stacked object counts is
    within ``gate_max_sigma`` (1.0, unchanged from W3) of the stack's Poisson
    floor, at every rung and every area floor.
2.  **Signal recovery** -- a pre-registered Carrington-fixed test signal,
    injected into the raw frames and then put through the whole chain, must
    still be recovered at >= ``signal_recovery_min`` (0.5) of the object-count
    excess the RAW field recovers.  A correction that erases the systematic by
    erasing all the structure passes test 1 and fails this one.

The recovery run RE-MEASURES the law on the injected data (via
``measure_clv_quantiles.py --inject``), because in the real case nobody knows
which pixels are signal.  Fitting on clean data and applying to injected data
would flatter the method.

OUT-OF-SAMPLE BY CONSTRUCTION.  ``split_sample: carrington_rotation_parity``:
a frame in an even Carrington rotation is conditioned with the model fitted on
the ODD rotations and vice versa, so the correction applied to a frame was
never fitted on that frame.

    python pipelines/test_h1_q.py --detach
    python pipelines/test_h1_q.py --status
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
from stereo_butterflai.harvest import runner                               # noqa: E402
from stereo_butterflai.io import store                                     # noqa: E402
from stereo_butterflai.photometry import (clv, condition, decompose, gate,  # noqa: E402
                                          quantile_eps as qe)
from stereo_butterflai.photometry.efficiency import EfficiencyModel        # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402
from stereo_butterflai.runstate import append_ledger, read_ledger          # noqa: E402

from _w3_common import (PREFIX, atomic_write_table, cube_path,             # noqa: E402
                        efficiency_path, geometry_cube_path, photometry_dir,
                        quantile_bins, quantile_model_path, science_frames,
                        sha256_of, work_hash, work_hash_q)
from condition_cube import observer_wide                                   # noqa: E402
from test_h1 import _detect_rows, obj_dir                                  # noqa: E402

STAGE = "h1q"
LEDGER = ".h1q_done.jsonl"

#: the variants this stage detects.  raw and conditioned WITHOUT injection are
#: not here: W3 already wrote them, with the same detector, the same rungs and
#: the same frames, into h1_shards.  Re-running them would cost 90 minutes to
#: reproduce bit-identical numbers.
NEW_VARIANTS = ("conditioned_q", "conditioned_q_mufloor",
                "raw_inj", "conditioned_inj", "conditioned_q_inj")


def objq_dir() -> Path:
    d = photometry_dir() / "h1q_shards"
    d.mkdir(parents=True, exist_ok=True)
    return d


# ------------------------------------------------------------------ the fit
def fit_split_models(table: str, suffix: str, cfg) -> dict[str, qe.QuantileEfficiency]:
    """Fit ``a(lat, q)`` on all rotations and on each rotation parity.

    Returns ``{"all": .., "even": .., "odd": ..}``, where ``even`` is fitted on
    the EVEN Carrington rotations -- so it is the model applied to frames in
    ODD rotations.  The caller does that swap; naming the model by the data it
    saw rather than by where it is used is the only way the npz is readable on
    its own.
    """
    quantiles, mu_edges, lat_edges = quantile_bins(cfg)
    ncell = (len(mu_edges) - 1) * (len(lat_edges) - 1)
    df = pd.read_parquet(photometry_dir() / table)
    out = {}
    for split in ("all", "even", "odd"):
        sub = (df if split == "all" else
               df[df.rotation % 2 == (0 if split == "even" else 1)])
        shards = [g for _, g in sub.groupby("frame_index", sort=True)]
        T, n = qe.stack_knots(shards, quantiles, ncell)
        a = qe.fit_a(T, n, mu_edges=mu_edges, lat_edges=lat_edges)
        a, moved = qe.enforce_monotone_in_q(a)
        m = qe.QuantileEfficiency(quantiles=quantiles, mu_edges=mu_edges,
                                  lat_edges=lat_edges, knots=T, a=a,
                                  n_frames=n, monotone_movement=moved,
                                  split=split + suffix)
        m.write(quantile_model_path(split + suffix))
        worst = m.check_monotone()
        print(f"  {split + suffix:10s}  {len(shards):5d} frames  "
              f"{int((n > 0).sum()):4d}/{ncell} cells  "
              f"a(eq) {a[0, 0]:+.3f} -> {a[-1, 0]:+.3f} over q  "
              f"isotonic movement {moved:.3f}  "
              f"worst reordering {worst:.2e}", flush=True)
        if worst > 1e-9:
            raise SystemExit(f"model {split + suffix} reorders pixels "
                             f"({worst:.2e}); the map must be monotone")
        out[split] = m
    return out


def model_for(models: dict, rotation: int) -> qe.QuantileEfficiency:
    """The OUT-OF-SAMPLE model: an even-rotation frame gets the odd-fit model."""
    return models["odd" if rotation % 2 == 0 else "even"]


def main() -> int:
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
                      status_cmd="python pipelines/test_h1_q.py --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    cfg = load_config()
    pre, ph = cfg.preregistered, cfg.photometry
    sa = pre.second_attempt
    whash, whash_q = work_hash(), work_hash_q()
    rungs = list(pre.threshold_ladder)
    floors = sorted(pre.min_area_deg2)
    mu_floor = float(pre.mu_floor_robustness)
    nbins = int(ph["gate_lon_bins"])
    recov_min = float(sa["signal_recovery_min"])
    injection = sa["injection"]

    print(f"PRE-REGISTERED SECOND ATTEMPT: model {sa['model']!r}, "
          f"split {sa['split_sample']!r}")
    print(f"  gate_max_sigma {pre.gate_max_sigma} (unchanged from W3), "
          f"signal_recovery_min {recov_min}")
    print(f"  injection {dict(injection)}\n")

    print("--- fitting a(lat, q) on the clean stack ---", flush=True)
    models = fit_split_models("clv_quantiles.parquet", "", cfg)
    print("--- fitting a(lat, q) on the INJECTED stack ---", flush=True)
    models_inj = fit_split_models("clv_quantiles_inj.parquet", "_inj", cfg)

    sci = science_frames()
    if a.limit:
        sci = sci.iloc[np.linspace(0, len(sci) - 1, a.limit).round().astype(int)]
    wide = observer_wide()
    l0_of = dict(zip(wide.t_obs, wide["carr_lon|Earth"]))

    cube = store.open_cube(cube_path())
    geom = store.open_cube(geometry_cube_path())
    eps = EfficiencyModel.read(efficiency_path())
    blob = gate.injected_signal(injection)

    ledger = photometry_dir() / LEDGER
    done = read_ledger(ledger, whash_q)
    todo = ([] if a.report_only
            else [r for _, r in sci.iterrows() if str(int(r.frame_index)) not in done])
    print(f"\n{len(sci)} science frames, {len(done)} already done, "
          f"{len(todo)} to do", flush=True)

    if todo:
        with runner.Runner(STAGE, total=len(todo), prefix=PREFIX) as run:
            for k, r in enumerate(todo):
                if run.stopping:
                    break
                i = int(r.frame_index)
                try:
                    rot = int(clv.carrington_rotation(r.t_obs))
                    qs = float(r.quiet_sun)
                    raw = cube.euv304.isel(time=i).values
                    mu = geom.mu.isel(time=i).values
                    mq = model_for(models, rot)
                    mqi = model_for(models_inj, rot)

                    cq, _ = qe.conditioned_frame_q(raw, mu, qs, mq)
                    cq_floor = np.where(np.isfinite(mu) & (mu >= mu_floor),
                                        cq, np.nan)
                    raw_i = raw + blob * qs
                    ci, _ = condition.conditioned_frame(raw_i, mu, qs, eps)
                    cqi, _ = qe.conditioned_frame_q(raw_i, mu, qs, mqi)

                    # the brightness-space profile, for the m-mode table.
                    # apply_floor=False on every conditioned field: the D15
                    # floor is in DN/s and these are dimensionless (D16).
                    np.savez_compressed(
                        objq_dir() / f"profq_{i:05d}.npz",
                        conditioned_q=decompose.longitude_profile(
                            cq, float(ph["decompose_lat_limit"]),
                            apply_floor=False).astype("float32"))

                    rows = []
                    rows += _detect_rows(cq, rungs, floors[0], None, rot, i,
                                         "conditioned_q")
                    rows += _detect_rows(cq_floor, rungs, floors[0], None, rot, i,
                                         "conditioned_q_mufloor")
                    rows += _detect_rows(raw_i, rungs, floors[0], qs, rot, i,
                                         "raw_inj")
                    rows += _detect_rows(ci, rungs, floors[0], None, rot, i,
                                         "conditioned_inj")
                    rows += _detect_rows(cqi, rungs, floors[0], None, rot, i,
                                         "conditioned_q_inj")
                    df = (pd.concat(rows, ignore_index=True) if rows
                          else pd.DataFrame(columns=["frame_index", "rotation",
                                                     "variant", "rung", "lon",
                                                     "lat", "area_deg2"]))
                    df["l0"] = float(l0_of[r.t_obs])
                    shard = objq_dir() / f"objq_{i:05d}.parquet"
                    atomic_write_table(df, shard)
                except Exception as exc:                        # noqa: BLE001
                    run.log(f"  frame {i} FAILED: {exc}")
                    append_ledger(ledger, {"ok": False, "path": str(i),
                                           "frame_index": i, "error": str(exc),
                                           "work_hash": whash_q})
                    run.progress(failed=1)
                    continue
                append_ledger(ledger, {
                    "ok": True, "path": str(i), "frame_index": i,
                    "t_obs": r.t_obs.isoformat(), "rotation": rot,
                    "obj_shard": shard.name, "sha256": sha256_of(shard),
                    "n_objects": int(len(df)), "work_hash": whash_q})
                run.progress(done=1)
                if k % 100 == 0:
                    run.log(f"  frame {i}  {len(df)} object rows")

    # ================================================================ report
    rows = read_ledger(ledger, whash_q)
    if not rows:
        raise SystemExit("no completed frames")
    keys = sorted(rows, key=int)
    print(f"\naggregating {len(keys)} frames", flush=True)

    objs = []
    for k in keys:
        p = objq_dir() / rows[k]["obj_shard"]
        if p.exists() and sha256_of(p) == rows[k]["sha256"]:
            objs.append(pd.read_parquet(p))
    cat = pd.concat(objs, ignore_index=True)

    # W3's own raw / conditioned detections, same detector, same frames.
    old = read_ledger(photometry_dir() / ".h1_done.jsonl", whash)
    oldobjs = []
    for k in sorted(set(old) & set(keys), key=int):
        p = obj_dir() / old[k]["obj_shard"]
        if p.exists() and sha256_of(p) == old[k]["sha256"]:
            oldobjs.append(pd.read_parquet(p))
    if oldobjs:
        prev = pd.concat(oldobjs, ignore_index=True)
        prev = prev[prev.variant.isin(("raw", "conditioned"))]
        cat = pd.concat([cat, prev], ignore_index=True)
        print(f"  reusing {len(prev)} raw/conditioned detections from W3 "
              f"(same detector, same frames, hash {whash})")
    cat["rel_lon"] = gate.observer_frame_longitude(cat.lon.to_numpy(),
                                                   cat.l0.to_numpy())

    # ---- brightness space, for the m-mode continuity table -----------------
    tmap = dict(zip(sci.frame_index.astype(int), sci.t_obs))
    P, shifts = [], []
    for k in keys:
        i = int(k)
        p = objq_dir() / f"profq_{i:05d}.npz"
        if p.exists():
            P.append(np.load(p)["conditioned_q"])
            shifts.append(float(l0_of[tmap[i]]))
    bright = []
    if P:
        d = decompose.decompose(np.asarray(P, dtype=float), np.asarray(shifts),
                                iterations=int(ph["decompose_iterations"]))
        spec = decompose.mode_spectrum(d["g"], int(ph["decompose_max_mode"]))
        bright.append({"variant": "conditioned_q", "rms_f": d["rms_f"],
                       "rms_g": d["rms_g"], "amp_f": d["amp_f"],
                       "amp_g": d["amp_g"],
                       "ratio_g_over_f": d["ratio_g_over_f"],
                       "rms_residual": d["rms_residual"],
                       **{f"m{m + 1}": float(s) for m, s in enumerate(spec)}})
        print("\n--- HAZARD H1, BRIGHTNESS SPACE (W3: raw m3 = 25.24, "
              "quiet-Sun conditioned m3 = 13.31) ---")
        print(f"  conditioned_q  rms f {d['rms_f']:.4f}  rms g {d['rms_g']:.4f}  "
              f"g/f amplitude {d['ratio_g_over_f'] * 100:5.1f}%")
        print(f"                 |FFT| m=1..{len(spec)}: "
              + "  ".join(f"{s:.2f}" for s in spec))
        atomic_write_table(pd.DataFrame(bright),
                           photometry_dir() / "h1q_brightness.parquet")

    # ---- object space: THE GATE -------------------------------------------
    print(f"\n--- THE GATE: object space, {len(cat)} detections, "
          f"gate_max_sigma = {pre.gate_max_sigma} (pre-registered, unchanged) ---")
    res = []
    for v in ("raw", "conditioned", "conditioned_q", "conditioned_q_mufloor"):
        for thr in rungs:
            for fl in floors:
                s = cat[(cat.variant == v) & (cat.rung == thr)
                        & (cat.area_deg2 >= fl)]
                if len(s) < 50:
                    continue
                counts, _ = gate.profile_by_rotation(
                    s.rel_lon.to_numpy(), s.rotation.to_numpy(), nbins)
                g = gate.gate_statistic(counts, mode=3)
                g.update(variant=v, rung=thr, min_area=fl,
                         passes=bool(g["sigma_poisson"] <= pre.gate_max_sigma))
                res.append(g)
    gdf = pd.DataFrame(res)
    gdf["split"] = "all"

    # "report both directions" (preregistered.second_attempt.split_sample):
    # the even-rotation frames were conditioned with the model fitted on the
    # ODD rotations and vice versa, so each half is already out of sample.
    # Scoring the halves separately is what shows the two agree -- a
    # correction that only flattens one parity is fitting noise.
    for par, name in ((0, "even_rotations"), (1, "odd_rotations")):
        for thr in rungs:
            for fl in floors:
                s = cat[(cat.variant == "conditioned_q") & (cat.rung == thr)
                        & (cat.area_deg2 >= fl) & (cat.rotation % 2 == par)]
                if len(s) < 50:
                    continue
                counts, _ = gate.profile_by_rotation(
                    s.rel_lon.to_numpy(), s.rotation.to_numpy(), nbins)
                g = gate.gate_statistic(counts, mode=3)
                g.update(variant="conditioned_q", rung=thr, min_area=fl,
                         split=name,
                         passes=bool(g["sigma_poisson"] <= pre.gate_max_sigma))
                res.append(g)
    gdf = pd.DataFrame(res)
    gdf["split"] = gdf["split"].fillna("all")
    atomic_write_table(gdf, photometry_dir() / "h1q_gate.parquet")
    print(f"  {'variant':24s} {'split':>14s} {'rung':>5s} {'area':>5s} "
          f"{'N':>7s} {'m3 frac':>8s} {'sigma_P':>8s} {'sigma_E':>8s}  verdict")
    for _, r in gdf.iterrows():
        print(f"  {r.variant:24s} {r.split:>14s} {r.rung:5.1f} {r.min_area:5.0f} "
              f"{int(r.n_detections):7d} {r.frac_m * 100:7.2f}% "
              f"{r.sigma_poisson:8.2f} {r.sigma_empirical:8.2f}  "
              f"{'PASS' if r.passes else 'FAIL'}")

    # ---- signal recovery ---------------------------------------------------
    lonc = (np.arange(nbins) + 0.5) * 360.0 / nbins
    pairs = {"raw": "raw_inj", "conditioned": "conditioned_inj",
             "conditioned_q": "conditioned_q_inj"}
    print(f"\n--- SIGNAL RECOVERY: a Carrington-fixed signal at "
          f"{injection['lon_deg']} deg, amplitude {injection['amplitude']} "
          f"of the quiet Sun ---")
    print(f"  {'variant':16s} {'rung':>5s} {'area':>5s} {'clean':>8s} "
          f"{'injected':>9s} {'excess':>8s} {'vs raw':>8s}")
    rec = []
    for thr in rungs:
        for fl in floors:
            ex = {}
            for base, inj in pairs.items():
                def _counts(v):
                    s = cat[(cat.variant == v) & (cat.rung == thr)
                            & (cat.area_deg2 >= fl)]
                    h, _ = np.histogram(s.lon.to_numpy() % 360.0, bins=nbins,
                                        range=(0.0, 360.0))
                    return h.astype(float)
                d = gate.signal_recovery(_counts(inj), _counts(base), lonc,
                                         injection)
                ex[base] = d
            for base in pairs:
                frac = (ex[base]["excess"] / ex["raw"]["excess"]
                        if ex["raw"]["excess"] > 0 else np.nan)
                rec.append({"variant": base, "rung": float(thr),
                            "min_area": float(fl),
                            "n_clean": ex[base]["n_reference"],
                            "n_injected": ex[base]["n_injected"],
                            "excess": ex[base]["excess"],
                            "recovered_vs_raw": frac,
                            "passes": bool(np.isfinite(frac)
                                           and frac >= recov_min)})
                print(f"  {base:16s} {thr:5.1f} {fl:5.0f} "
                      f"{ex[base]['n_reference']:8.0f} "
                      f"{ex[base]['n_injected']:9.0f} "
                      f"{ex[base]['excess']:8.0f} "
                      + ("    ----" if base == "raw" else f"{frac:8.2f}"))
    rdf = pd.DataFrame(rec)
    atomic_write_table(rdf, photometry_dir() / "h1q_recovery.parquet")

    # ---- THE JOINT VERDICT -------------------------------------------------
    g_q = gdf[(gdf.variant == "conditioned_q") & (gdf.split == "all")]
    g_half = gdf[(gdf.variant == "conditioned_q") & (gdf.split != "all")]
    r_q = rdf[rdf.variant == "conditioned_q"]
    g_all, g_any = bool(g_q.passes.all()), bool(g_q.passes.any())
    r_all = bool(r_q.passes.all())
    if g_all and r_all:
        verdict = "PASS: gate and signal recovery at every rung and area floor"
    elif g_any and r_all:
        verdict = "PARTIAL: recovery holds, gate passes at some rungs only"
    elif g_all and not r_all:
        verdict = ("FAIL: gate passes but the correction destroys the signal "
                   "it is supposed to preserve")
    elif g_any:
        verdict = "FAIL: gate passes at some rungs only AND recovery is short"
    else:
        verdict = "FAIL: gate fails at every rung"
    print(f"\n  PRE-REGISTERED JOINT VERDICT: {verdict}")
    print(f"    gate   : {int(g_q.passes.sum())}/{len(g_q)} cells within "
          f"{pre.gate_max_sigma} sigma  "
          f"(best {g_q.sigma_poisson.min():.2f}, worst "
          f"{g_q.sigma_poisson.max():.2f})")
    print(f"    recovery: {int(r_q.passes.sum())}/{len(r_q)} cells at or above "
          f"{recov_min} of raw  (range {r_q.recovered_vs_raw.min():.2f} - "
          f"{r_q.recovered_vs_raw.max():.2f})")
    if len(g_half):
        print(f"    split   : even-rotation half "
              f"{int(g_half[g_half.split == 'even_rotations'].passes.sum())}/"
              f"{len(g_half[g_half.split == 'even_rotations'])} cells, "
              f"odd-rotation half "
              f"{int(g_half[g_half.split == 'odd_rotations'].passes.sum())}/"
              f"{len(g_half[g_half.split == 'odd_rotations'])} cells "
              f"-- each conditioned with the model fitted on the OTHER half")
    if not g_q.passes.all():
        print("    gate failing cells: " + ", ".join(
            f"{r.rung}x/{r.min_area:.0f}deg2 at {r.sigma_poisson:.2f}s"
            for _, r in g_q[~g_q.passes].iterrows()))
    print("    NOTE: sigma_P treats every detection as independent, so it is "
          "TOO TIGHT -- at 12 h\n"
          "    cadence one object is re-detected on ~10 frames.  It errs "
          "toward killing Headline B.")

    write_manifest(photometry_dir() / "h1q.manifest.json", build_manifest(
        step="W3b", inputs=[cube_path(), geometry_cube_path(),
                            efficiency_path(),
                            photometry_dir() / "clv_quantiles.parquet",
                            photometry_dir() / "clv_quantiles_inj.parquet"],
        outputs=[photometry_dir() / "h1q_gate.parquet",
                 photometry_dir() / "h1q_recovery.parquet",
                 photometry_dir() / "h1q_brightness.parquet"],
        params={"photometry_q_section_hash": whash_q,
                "photometry_section_hash": whash,
                "n_frames": len(keys), "model": sa["model"],
                "split_sample": sa["split_sample"],
                "gate_max_sigma": pre.gate_max_sigma,
                "signal_recovery_min": recov_min,
                "injection": dict(injection),
                "verdict": verdict,
                "note": "the pre-registered second attempt at the gate, with "
                        "a brightness-dependent epsilon; out-of-sample by "
                        "Carrington-rotation parity; the law for the recovery "
                        "run is re-fitted ON the injected data"}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
