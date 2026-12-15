#!/usr/bin/env python
"""W3 stage 4: THE GATE.  Re-derive hazard H1 and decide whether Headline B lives.

Two measurements of the same systematic, in the two spaces that matter.

**Brightness space**, for continuity with the scoping number.  Each frame's
longitude profile is decomposed into a Carrington-fixed term ``f(phi)`` plus an
observer-locked term ``g(phi - L0)``, and the azimuthal mode spectrum of ``g``
is reported BEFORE and AFTER conditioning.  Scoping, on byte-scaled PNGs over a
50-day block, found ``g`` dominated by m = 3 at ~44% of the Carrington-fixed
amplitude.

**Object space**, where the gate is decided, because brightness is not the
science -- detections are.  The provisional detector runs at every rung of the
pre-registered ladder on the raw and the conditioned cube, objects are binned
by longitude in the observer frame, and the modulation is scored against the
pre-registered ``gate_max_sigma``.

WHY W3 CAN IDENTIFY THE SEPARATION AND SCOPING COULD NOT.  Over a 50-day block
``f`` and ``g`` are partly degenerate.  Over the science window the observer
configuration moves ~80 deg -- the A-B gap through the far side runs 182 deg in
2011Q1 to 326 deg in 2014Q3 -- so the observer-locked pattern slides bodily
through the Carrington frame and the degeneracy lifts.

A THIRD VARIANT IS RUN AND REPORTED, NEVER PRIMARY: the same thing again under
a hard ``mu`` floor.  It is the robustness check the PI asked for, and the
reason it is not primary is itself measured -- the floor's mask is a
three-lobed truncation locked to the sub-observer frame, so it rotates at the
Carrington rate, which is hazard H1's own morphology turned into a hard
aperture.

    python pipelines/test_h1.py --detach
    python pipelines/test_h1.py --status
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
from stereo_butterflai.detect import baseline                              # noqa: E402
from stereo_butterflai.harvest import runner                               # noqa: E402
from stereo_butterflai.io import store                                     # noqa: E402
from stereo_butterflai.photometry import clv, decompose, gate              # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402
from stereo_butterflai.runstate import append_ledger, read_ledger          # noqa: E402

from _w3_common import (PREFIX, atomic_write_table, conditioned_cube_path,  # noqa: E402
                        cube_path, geometry_cube_path, photometry_dir,
                        science_frames, sha256_of, work_hash)
from condition_cube import observer_wide                                   # noqa: E402

STAGE = "h1"
LEDGER = ".h1_done.jsonl"
VARIANTS = ("raw", "conditioned", "conditioned_mufloor")


def obj_dir() -> Path:
    d = photometry_dir() / "h1_shards"
    d.mkdir(parents=True, exist_ok=True)
    return d


def _detect_rows(field, rungs, min_area, reference, rotation, i, variant):
    rows = []
    for thr in rungs:
        lab, areas = baseline.detect(field, thr, min_area, reference=reference)
        if not areas:
            continue
        t = baseline.object_table(lab, areas)
        rows.append(pd.DataFrame({
            "frame_index": i, "rotation": rotation, "variant": variant,
            "rung": float(thr), "lon": t["lon"], "lat": t["lat"],
            "area_deg2": t["area_deg2"]}))
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--report-only", action="store_true",
                    help="skip the per-frame pass and re-aggregate what exists")
    a = ap.parse_args()

    if a.status:
        return runner.print_status(STAGE)
    if a.detach and not runner.is_detached_child():
        runner.detach(STAGE, prefix=PREFIX,
                      status_cmd="python pipelines/test_h1.py --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    cfg = load_config()
    pre, ph = cfg.preregistered, cfg.photometry
    whash = work_hash()
    rungs = list(pre.threshold_ladder)
    floors = sorted(pre.min_area_deg2)
    mu_floor = float(pre.mu_floor_robustness)
    nbins = int(ph["gate_lon_bins"])

    sci = science_frames()
    if a.limit:
        sci = sci.iloc[np.linspace(0, len(sci) - 1, a.limit).round().astype(int)]
    wide = observer_wide()
    l0_of = dict(zip(wide.t_obs, wide["carr_lon|Earth"]))

    cube = store.open_cube(cube_path())
    cond = store.open_cube(conditioned_cube_path())
    geom = store.open_cube(geometry_cube_path())

    ledger = photometry_dir() / LEDGER
    done = read_ledger(ledger, whash)
    todo = ([] if a.report_only
            else [r for _, r in sci.iterrows() if str(int(r.frame_index)) not in done])
    print(f"{len(sci)} science frames, {len(done)} already done, {len(todo)} to do",
          flush=True)

    if todo:
        with runner.Runner(STAGE, total=len(todo), prefix=PREFIX) as run:
            for k, r in enumerate(todo):
                if run.stopping:
                    break
                i = int(r.frame_index)
                try:
                    rot = int(clv.carrington_rotation(r.t_obs))
                    raw = cube.euv304.isel(time=i).values
                    con = cond.contrast.isel(time=i).values
                    mu = geom.mu.isel(time=i).values

                    # --- brightness space: the two longitude profiles
                    prof_raw = decompose.longitude_profile(
                        raw, float(ph["decompose_lat_limit"]))
                    # apply_floor=False: the D15 floor is 10 DN/s and the
                    # contrast sits near 1, so flooring it would mark all but
                    # the brightest pixels as no-data.  C was already floored
                    # on the raw data it was built from.
                    prof_con = decompose.longitude_profile(
                        con, float(ph["decompose_lat_limit"]), apply_floor=False)
                    np.savez_compressed(obj_dir() / f"prof_{i:05d}.npz",
                                        raw=prof_raw.astype("float32"),
                                        conditioned=prof_con.astype("float32"))

                    # --- object space: detect once per (variant, rung) at the
                    # SMALLEST area floor; the larger floor is applied later on
                    # the table, so the two floors cost one detection, not two.
                    con_floor = np.where(np.isfinite(mu) & (mu >= mu_floor),
                                         con, np.nan)
                    # THE THRESHOLD POLICY IS THE SAME ON BOTH FIELDS, which
                    # is the only way the two are comparable.  A rung means "a
                    # multiple of THIS frame's own quiet-Sun level" (the
                    # pre-registered policy, defect D4 / hazard H2) -- for the
                    # raw frame that is the manifest's quiet_sun, and for the
                    # contrast it is the contrast's own band median, which is
                    # NOT 1.0: epsilon is normalised at disk centre, so the
                    # band median of C sits near 0.78.  Hard-coding 1.0 here
                    # would silently detect the conditioned cube at a ~2.0x
                    # rung while calling it 1.6x.
                    rows = []
                    rows += _detect_rows(raw, rungs, floors[0],
                                         float(r.quiet_sun), rot, i, "raw")
                    rows += _detect_rows(con, rungs, floors[0], None, rot, i,
                                         "conditioned")
                    rows += _detect_rows(con_floor, rungs, floors[0], None, rot, i,
                                         "conditioned_mufloor")
                    df = (pd.concat(rows, ignore_index=True) if rows
                          else pd.DataFrame(columns=["frame_index", "rotation",
                                                     "variant", "rung", "lon",
                                                     "lat", "area_deg2"]))
                    df["l0"] = float(l0_of[r.t_obs])
                    shard = obj_dir() / f"obj_{i:05d}.parquet"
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
                    "obj_shard": shard.name, "sha256": sha256_of(shard),
                    "n_objects": int(len(df)), "work_hash": whash})
                run.progress(done=1)
                if k % 100 == 0:
                    run.log(f"  frame {i}  {len(df)} object rows")

    # ================================================================ report
    rows = read_ledger(ledger, whash)
    if not rows:
        raise SystemExit("no completed frames")
    keys = sorted(rows, key=int)
    print(f"\naggregating {len(keys)} frames", flush=True)

    # ---- brightness space --------------------------------------------------
    idx = [int(k) for k in keys]
    prof = {v: [] for v in ("raw", "conditioned")}
    shifts = []
    tmap = dict(zip(sci.frame_index.astype(int), sci.t_obs))
    for i in idx:
        p = obj_dir() / f"prof_{i:05d}.npz"
        if not p.exists():
            continue
        z = np.load(p)
        prof["raw"].append(z["raw"])
        prof["conditioned"].append(z["conditioned"])
        shifts.append(float(l0_of[tmap[i]]))
    shifts = np.asarray(shifts)

    bright = []
    print("\n--- HAZARD H1, BRIGHTNESS SPACE "
          "(scoping, PNG, 50-day block: m=3 dominant, g/f ~ 44%) ---")
    for v in ("raw", "conditioned"):
        P = np.asarray(prof[v], dtype=float)
        d = decompose.decompose(P, shifts, iterations=int(ph["decompose_iterations"]))
        spec = decompose.mode_spectrum(d["g"], int(ph["decompose_max_mode"]))
        bright.append({"variant": v, "rms_f": d["rms_f"], "rms_g": d["rms_g"],
                       "amp_f": d["amp_f"], "amp_g": d["amp_g"],
                       "ratio_g_over_f": d["ratio_g_over_f"],
                       "rms_residual": d["rms_residual"],
                       **{f"m{m + 1}": float(s) for m, s in enumerate(spec)}})
        print(f"  {v:12s} rms f {d['rms_f']:.4f}  rms g {d['rms_g']:.4f}  "
              f"g/f amplitude {d['ratio_g_over_f'] * 100:5.1f}%")
        print(f"               |FFT| m=1..{len(spec)}: "
              + "  ".join(f"{s:.2f}" for s in spec))
    if len(bright) == 2 and bright[0]["ratio_g_over_f"]:
        print(f"  -> conditioning changes the observer-locked/Carrington-fixed "
              f"amplitude ratio from {bright[0]['ratio_g_over_f'] * 100:.1f}% "
              f"to {bright[1]['ratio_g_over_f'] * 100:.1f}%")
    atomic_write_table(pd.DataFrame(bright), photometry_dir() / "h1_brightness.parquet")

    # ---- object space: THE GATE -------------------------------------------
    objs = []
    for k in keys:
        p = obj_dir() / rows[k]["obj_shard"]
        if p.exists() and sha256_of(p) == rows[k]["sha256"]:
            objs.append(pd.read_parquet(p))
    cat = pd.concat(objs, ignore_index=True)
    cat["rel_lon"] = gate.observer_frame_longitude(cat.lon.to_numpy(),
                                                   cat.l0.to_numpy())
    print(f"\n--- THE GATE: object space, {len(cat)} detections, "
          f"gate_max_sigma = {pre.gate_max_sigma} (pre-registered) ---")

    res = []
    for v in VARIANTS:
        for thr in rungs:
            for fl in floors:
                s = cat[(cat.variant == v) & (cat.rung == thr)
                        & (cat.area_deg2 >= fl)]
                if len(s) < 50:
                    continue
                counts, rots = gate.profile_by_rotation(
                    s.rel_lon.to_numpy(), s.rotation.to_numpy(), nbins)
                g = gate.gate_statistic(counts, mode=3)
                g.update(variant=v, rung=thr, min_area=fl,
                         passes=bool(g["sigma_poisson"] <= pre.gate_max_sigma))
                res.append(g)
    gdf = pd.DataFrame(res)
    atomic_write_table(gdf, photometry_dir() / "h1_gate.parquet")

    hdr = (f"  {'variant':20s} {'rung':>5s} {'area':>5s} {'N':>7s} "
           f"{'m3 frac':>8s} {'sigma_P':>8s} {'sigma_E':>8s}  verdict")
    print(hdr)
    for _, r in gdf.iterrows():
        print(f"  {r.variant:20s} {r.rung:5.1f} {r.min_area:5.0f} "
              f"{int(r.n_detections):7d} {r.frac_m * 100:7.2f}% "
              f"{r.sigma_poisson:8.2f} {r.sigma_empirical:8.2f}  "
              f"{'PASS' if r.passes else 'FAIL'}")

    prim = gdf[gdf.variant == "conditioned"]
    verdict = ("PASS at every rung" if prim.passes.all() else
               "FAIL at every rung" if not prim.passes.any() else
               "PASS at some rungs only")
    print(f"\n  PRE-REGISTERED VERDICT (conditioned, every rung and area floor): "
          f"{verdict}")
    if not prim.passes.all():
        bad = prim[~prim.passes]
        print("    failing cells: " + ", ".join(
            f"{r.rung}x/{r.min_area:.0f}deg2 at {r.sigma_poisson:.2f} sigma"
            for _, r in bad.iterrows()))
    print("    NOTE: sigma_P treats every detection as independent.  At 12 h "
          "cadence one object is\n"
          "    re-detected on ~10 frames, so the true independent count is the "
          "number of TRACKS,\n"
          "    which W5 supplies.  The Poisson floor is therefore TOO TIGHT -- "
          "it errs toward\n"
          "    killing Headline B, not toward waving it through.  sigma_E uses "
          "the rotation-to-\n"
          "    rotation scatter instead and absorbs that correlation.")

    write_manifest(photometry_dir() / "h1.manifest.json", build_manifest(
        step="W3", inputs=[cube_path(), conditioned_cube_path()],
        outputs=[photometry_dir() / "h1_gate.parquet",
                 photometry_dir() / "h1_brightness.parquet"],
        params={"photometry_section_hash": whash, "n_frames": len(keys),
                "gate_max_sigma": pre.gate_max_sigma,
                "gate_lon_bins": nbins, "verdict": verdict,
                "mu_floor_robustness": mu_floor,
                "note": "H1 re-derived on the FITS against true emission "
                        "angles; gate stated in object space, brightness "
                        "space reported for continuity with scoping"}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
