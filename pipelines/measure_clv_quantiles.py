#!/usr/bin/env python
"""W3b stage 1: the centre-to-limb law at a LADDER of brightness quantiles.

W3 stage 1 measured one curve -- the p10 quiet-Sun tracer -- and W3 stage 3
divided every pixel by it.  Defect D20 is the measurement that this is wrong:
the limb/centre ratio falls monotonically with brightness percentile and
reverses sign, so the active-region cores that drive detection obey a
different law from the quiet Sun that epsilon was fitted on.

This stage measures the law at every pre-registered quantile
(``preregistered.second_attempt.quantiles``), binned in (mu, |lat|), one shard
per frame.  Same shape as W3 stage 1 and the same resume guarantee: a hard
kill costs one frame.

The three one-observer frames are excluded from the law, as they were from
epsilon, and for the same reason -- a frame missing a third of the Sun must not
shape the correction.  They are still conditioned and detected on.

    python pipelines/measure_clv_quantiles.py --detach
    python pipelines/measure_clv_quantiles.py --status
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
from stereo_butterflai.photometry import clv, gate, quantile_eps as qe     # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402
from stereo_butterflai.runstate import append_ledger, read_ledger          # noqa: E402

from _w3_common import (PREFIX, atomic_write_table, cube_path,             # noqa: E402
                        geometry_cube_path, photometry_dir,
                        quantile_bins, quantile_shard_dir, science_frames,
                        sha256_of, work_hash_q)

STAGE = "clvq"
LEDGER = ".clvq_done.jsonl"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--min-pixels", type=int, default=500)
    ap.add_argument("--inject", action="store_true",
                    help="measure the law on frames carrying the pre-registered "
                         "Carrington-fixed test signal.  The recovery test must "
                         "re-fit on the injected data, because in the real case "
                         "nobody knows which pixels are signal.")
    a = ap.parse_args()

    stage = STAGE + ("_inj" if a.inject else "")
    ledger_name = LEDGER if not a.inject else ".clvq_inj_done.jsonl"
    if a.status:
        return runner.print_status(stage)
    if a.detach and not runner.is_detached_child():
        runner.detach(stage, prefix=PREFIX,
                      status_cmd=f"python pipelines/measure_clv_quantiles.py --status"
                                 f"{' --inject' if a.inject else ''}")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    cfg = load_config()
    whash = work_hash_q()
    quantiles, mu_edges, lat_edges = quantile_bins(cfg)
    ncell = (len(mu_edges) - 1) * (len(lat_edges) - 1)

    sci = science_frames(drop_flagged=True)
    if a.limit:
        sci = sci.iloc[np.linspace(0, len(sci) - 1, a.limit).round().astype(int)]
    cube = store.open_cube(cube_path())
    geom = store.open_cube(geometry_cube_path())
    injection = cfg.preregistered.second_attempt["injection"]
    blob = gate.injected_signal(injection) if a.inject else None
    if a.inject:
        print(f"  INJECTING the pre-registered signal: {injection}", flush=True)

    ledger = photometry_dir() / ledger_name
    done = read_ledger(ledger, whash)
    todo = [r for _, r in sci.iterrows() if str(int(r.frame_index)) not in done]
    print(f"{len(sci)} clean science frames, {len(done)} done, {len(todo)} to do",
          flush=True)
    print(f"  quantiles {list(quantiles)}", flush=True)
    print(f"  {len(mu_edges) - 1} mu bins x {len(lat_edges) - 1} lat bins "
          f"= {ncell} cells", flush=True)

    if todo:
        with runner.Runner(stage, total=len(todo), prefix=PREFIX) as run:
            for k, r in enumerate(todo):
                if run.stopping:
                    break
                i = int(r.frame_index)
                try:
                    frame = cube.euv304.isel(time=i).values
                    if blob is not None:
                        frame = frame + blob * float(r.quiet_sun)
                    mu = geom.mu.isel(time=i).values
                    d = qe.frame_knots(frame, mu, float(r.quiet_sun),
                                       quantiles=quantiles, mu_edges=mu_edges,
                                       lat_edges=lat_edges,
                                       min_pixels=int(a.min_pixels))
                    df = pd.DataFrame(d)
                    df["frame_index"] = i
                    df["rotation"] = int(clv.carrington_rotation(r.t_obs))
                    shard = quantile_shard_dir(a.inject) / f"{i:05d}.parquet"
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
                    "t_obs": r.t_obs.isoformat(),
                    "rotation": int(df["rotation"].iloc[0]) if len(df) else -1,
                    "shard": shard.name, "sha256": sha256_of(shard),
                    "n_cells": int(len(df)), "work_hash": whash})
                run.progress(done=1)
                if k % 200 == 0:
                    run.log(f"  frame {i}  {len(df)} populated cells")

    rows = read_ledger(ledger, whash)
    if not rows:
        raise SystemExit("no completed frames")
    print(f"\nassembling from {len(rows)} shards", flush=True)
    bad = []
    frames_used = []
    for key, rec in rows.items():
        p = quantile_shard_dir(a.inject) / rec["shard"]
        if not p.exists() or sha256_of(p) != rec["sha256"]:
            bad.append(rec["shard"])
            continue
        frames_used.append((int(rec["frame_index"]), int(rec["rotation"]), p))
    if bad:
        raise SystemExit(f"{len(bad)} shards missing or changed since the "
                         f"ledger recorded them: {bad[:5]}")
    print(f"  {len(frames_used)} shards verified against their sha256",
          flush=True)

    # The assembled table is kept whole so the split-sample fit can select
    # rotations from it without re-reading 2443 files.
    allsh = pd.concat([pd.read_parquet(p) for _, _, p in frames_used],
                      ignore_index=True)
    out = photometry_dir() / ("clv_quantiles_inj.parquet" if a.inject
                              else "clv_quantiles.parquet")
    atomic_write_table(allsh, out)
    n_rot = allsh.rotation.nunique()
    print(f"  {len(allsh)} (frame, cell) rows over {n_rot} Carrington rotations")
    print(f"  wrote {out}")

    write_manifest(photometry_dir() / (f"clv_quantiles{'_inj' if a.inject else ''}"
                                       f".manifest.json"),
                   build_manifest(
                       step="W3b", inputs=[cube_path(), geometry_cube_path()],
                       outputs=[out],
                       params={"photometry_q_section_hash": whash,
                               "quantiles": [float(q) for q in quantiles],
                               "n_frames": len(frames_used),
                               "n_rotations": int(n_rot),
                               "n_cells": ncell,
                               "min_pixels_per_cell": int(a.min_pixels),
                               "injected": bool(a.inject),
                               "injection": (dict(injection) if a.inject else None),
                               "note": "the centre-to-limb law at a ladder of "
                                       "brightness quantiles; defect D20 is "
                                       "that this law is not the quiet-Sun "
                                       "one"}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
