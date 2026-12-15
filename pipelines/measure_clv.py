#!/usr/bin/env python
"""W3 stage 1: measure the 304 A centre-to-limb curve from the data.

For every clean science frame, bin the quiet-Sun tracer -- the p10 of
``I / quiet_sun`` -- into cells of (mu, |lat|, winning observer) and write ONE
SHARD PER FRAME.  The stack is assembled from the shards at the end.

WHY SHARDS AND NOT AN ACCUMULATOR.  An in-memory accumulator would make the
resume unit "the whole run": a kill at frame 2400 would cost 2400 frames.  With
a shard and an fsync'd ledger row per frame, a hard kill costs ONE frame.  That
is the guarantee docs/conventions.md section 4 asks for -- restartability, not
merely detachment -- and it is why this stage can be started and forgotten.

WHY A LOW PERCENTILE AND NOT THE MEDIAN.  Measured on 120 frames while
planning: per-frame CLV curves taken with the median are non-monotone and
change sign between frames, because each mu bin is a geometric locus that at a
given instant samples specific longitudes and real activity sits at specific
longitudes.  The p10 tracks the quiet Sun inside the bin instead of the bin's
mixture of quiet Sun and plage; over the same frames the p10 stack is monotone
and the three observers agree to 2-4%.

THE THREE ONE-OBSERVER FRAMES ARE EXCLUDED FROM THE STACK, not from the
project.  A frame missing a third of the Sun must not shape the curve; it is
still conditioned, detected on and counted in stage 3 and stage 4, with its
geometry corrected for the absent observer.

    python pipelines/measure_clv.py --detach
    python pipelines/measure_clv.py --status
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
from stereo_butterflai.io import store, tables                             # noqa: E402
from stereo_butterflai.photometry import clv                               # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402
from stereo_butterflai.runstate import append_ledger, read_ledger          # noqa: E402

from _w3_common import (PREFIX, atomic_write_table, bin_frames,            # noqa: E402
                        cube_path, geometry_cube_path, photometry_dir,
                        science_frames, sha256_of, shard_dir, stack_path,
                        work_hash)

STAGE = "clv"
LEDGER = ".clv_done.jsonl"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--limit", type=int, default=0,
                    help="process at most this many frames (development only)")
    a = ap.parse_args()

    if a.status:
        return runner.print_status(STAGE)
    if a.detach and not runner.is_detached_child():
        runner.detach(STAGE, prefix=PREFIX,
                      status_cmd="python pipelines/measure_clv.py --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    cfg = load_config()
    ph = cfg.photometry
    mu_edges, lat_edges, pcts = bin_frames(cfg)
    mu_c, lat_c = clv.bin_centres(mu_edges), clv.bin_centres(lat_edges)
    whash = work_hash()

    sci = science_frames(drop_flagged=True)
    if a.limit:
        sci = sci.iloc[np.linspace(0, len(sci) - 1, a.limit).round().astype(int)]
    print(f"{len(sci)} clean science frames "
          f"({len(science_frames())} science, 3 one-observer excluded from the fit)",
          flush=True)

    cube = store.open_cube(cube_path())
    geom = store.open_cube(geometry_cube_path())
    ledger = photometry_dir() / LEDGER
    done = read_ledger(ledger, whash)
    todo = [r for _, r in sci.iterrows() if str(int(r.frame_index)) not in done]
    print(f"{len(done)} already measured, {len(todo)} to do", flush=True)

    if todo:
        with runner.Runner(STAGE, total=len(todo), prefix=PREFIX) as run:
            for k, r in enumerate(todo):
                if run.stopping:
                    break
                i = int(r.frame_index)
                try:
                    frame = cube.euv304.isel(time=i).values
                    mu = geom.mu.isel(time=i).values
                    win = geom.winner.isel(time=i).values
                    out = clv.frame_tracer(
                        frame, mu, win, float(r.quiet_sun),
                        mu_edges=mu_edges, lat_edges=lat_edges,
                        percentiles=pcts, min_pixels=1)
                    df = pd.DataFrame(out)
                    df["frame_index"] = i
                    df["t_obs"] = r.t_obs.isoformat()
                    df["rotation"] = clv.carrington_rotation(r.t_obs)
                    df["mu_centre"] = mu_c[df["mu_bin"].to_numpy()]
                    df["lat_centre"] = lat_c[df["lat_bin"].to_numpy()]
                    shard = shard_dir() / f"{i:05d}.parquet"
                    atomic_write_table(df, shard)
                except Exception as exc:                       # noqa: BLE001
                    run.log(f"  frame {i} FAILED: {exc}")
                    append_ledger(ledger, {"ok": False, "path": str(i),
                                           "frame_index": i, "error": str(exc),
                                           "work_hash": whash})
                    run.progress(failed=1)
                    continue
                append_ledger(ledger, {
                    "ok": True, "path": str(i), "frame_index": i,
                    "t_obs": r.t_obs.isoformat(), "shard": shard.name,
                    "sha256": sha256_of(shard), "n_cells": int(len(df)),
                    "work_hash": whash})
                run.progress(done=1)
                if k % 200 == 0:
                    run.log(f"  frame {i}  {len(df)} cells")

    # ---- assemble.  The ledger is the index; a shard without a row is not a
    # completion, and a row whose shard no longer hashes the same is not either.
    rows = read_ledger(ledger, whash)
    shards, bad = [], []
    for key, row in sorted(rows.items(), key=lambda kv: int(kv[0])):
        p = shard_dir() / row["shard"]
        if not p.exists():
            bad.append((row["shard"], "missing"))
            continue
        if sha256_of(p) != row["sha256"]:
            bad.append((row["shard"], "sha256 mismatch"))
            continue
        shards.append(pd.read_parquet(p))
    if bad:
        print(f"  WARNING: {len(bad)} shard(s) rejected: {bad[:5]}", flush=True)
    if not shards:
        raise SystemExit("no usable shards; nothing to assemble")

    stack = clv.stack_frames(shards, percentiles=pcts,
                             min_frames=int(ph["min_frames_per_bin"]),
                             min_pixels=int(ph["min_pixels_per_bin"]))
    stack["mu_centre"] = mu_c[stack["mu_bin"].to_numpy()]
    stack["lat_centre"] = lat_c[stack["lat_bin"].to_numpy()]
    out = stack_path()
    atomic_write_table(stack, out)
    tables.check_columns(stack, ["mu_centre", "lat_centre", "winner",
                                 "p10", "n_frames", "in_fit_domain"],
                         name=str(out))

    fit = stack[stack.in_fit_domain]
    print(f"\n{len(shards)} frames -> {len(stack)} cells -> {out}")
    print(f"  in fit domain: {len(fit)} cells, mu {fit.mu_centre.min():.3f} "
          f"to {fit.mu_centre.max():.3f}")
    eq = fit[fit.lat_centre < 15]
    if len(eq):
        lo = eq[eq.mu_centre == eq.mu_centre.min()].p10.median()
        hi = eq[eq.mu_centre == eq.mu_centre.max()].p10.median()
        print(f"  |lat|<15 tracer: {hi:.4f} at mu {eq.mu_centre.max():.3f} "
              f"-> {lo:.4f} at mu {eq.mu_centre.min():.3f}  (ratio {lo / hi:.3f})")

    write_manifest(photometry_dir() / "clv_stack.manifest.json", build_manifest(
        step="W3", inputs=[cube_path(), geometry_cube_path()], outputs=[out],
        params={"photometry_section_hash": whash, "n_frames": len(shards),
                "tracer_percentile": int(ph["tracer_percentile"]),
                "min_frames_per_bin": int(ph["min_frames_per_bin"]),
                "min_pixels_per_bin": int(ph["min_pixels_per_bin"]),
                "note": "quiet-Sun tracer binned in (mu, |lat|, winner); the "
                        "three one-observer frames are excluded from the stack"}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
