#!/usr/bin/env python
"""W1 stage 2: mirrored FITS -> the working cube, frame manifest and slot table.

Reads every mirrored frame, computes its QC statistics on the NATIVE array,
reduces it to 0.4 deg/px with the documented edge rule, and writes it into its
own Zarr chunk.  Then assembles the frame manifest from the ingest ledger and
the observing-slot table from the archive index.

Resumable in the same way stage 1 is: a frame counts as ingested only once its
row is in the fsync'd ledger, so an interrupted run is finished by re-running
the same command.

    python pipelines/ingest_cube.py --detach
    python pipelines/ingest_cube.py --status
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd                                                   # noqa: E402

from stereo_butterflai import resources                               # noqa: E402
from stereo_butterflai.config import load_config                     # noqa: E402
from stereo_butterflai.harvest import cadence, index, ingest, mirror, runner  # noqa: E402
from stereo_butterflai.io import naming, store, tables                # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest  # noqa: E402

STAGE = "ingest"
CUBE_NAME = "euv304_harvest_0p4.zarr"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--wait", action="store_true")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--cube", type=Path, default=None)
    a = ap.parse_args()

    if a.status:
        return runner.print_status(STAGE)
    if a.wait:
        return runner.wait_for(STAGE)
    if a.detach and not runner.is_detached_child():
        runner.detach(STAGE, status_cmd="python pipelines/ingest_cube.py --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    cfg = load_config()
    raw_dir = cfg.path("raw_fits")
    snap_dir = cfg.path("data_root") / "raw"
    cube = a.cube or (cfg.path("cubes") / CUBE_NAME)
    ledger = cube.with_suffix(cube.suffix + ingest.LEDGER_NAME)

    df = index.load_index(snap_dir)
    hv = cfg.era["harvest"]
    rows = index.select_window(df, hv.start, hv.end)

    # Only frames that are actually on disk at full size go into the cube: the
    # cube's time axis must not claim a frame the mirror never finished.
    expect = mirror.expected_bytes()
    have = rows[[mirror.is_complete(raw_dir / n, expect) for n in rows["name"]]]
    have = have.reset_index(drop=True)
    if a.limit:
        have = have.head(a.limit)
    missing = len(rows) - len(have)
    print(f"{len(have)} mirrored frames of {len(rows)} listed "
          f"({missing} not yet downloaded)", flush=True)
    if not len(have):
        print("nothing to ingest; run pipelines/harvest_fits.py first")
        return 1

    sha_path = snap_dir / "mirror_sha256.json"
    sha_by_name = {}
    if sha_path.exists():
        import json
        sha_by_name = json.loads(sha_path.read_text())

    times = pd.to_datetime(have["t_obs"], utc=True).sort_values().dt.tz_localize(None)
    if not cube.exists():
        cube.parent.mkdir(parents=True, exist_ok=True)
        store.create_cube(cube, times.to_numpy())
        print(f"created cube {cube}  ({len(times)} frames)", flush=True)
    else:
        why = ingest.cube_mismatch(cube, len(times))
        if why:
            print(f"REFUSING: {why}\n"
                  f"  Finish the mirror first, then clear the cube and its "
                  f"ledger and re-run:\n"
                  f"    rm -rf {cube} {ledger} {cube.with_suffix('.frames.parquet')}",
                  file=sys.stderr)
            return 2
        print(f"cube exists: {cube}  ({len(times)} frames)", flush=True)

    tasks = ingest.build_tasks(have, raw_dir, cube, sha_by_name)
    print(resources.budget_line(), flush=True)

    with runner.Runner(STAGE, total=len(tasks)) as run:
        def report(row):
            if row.get("ok"):
                run.progress(done=1)
            else:
                run.progress(failed=1)
                run.log(f"FAILED {row.get('path')}: {row.get('error')}")

        counts = ingest.ingest(tasks, ledger, workers=a.workers,
                               on_result=report, should_stop=lambda: run.stopping)
        run.flush(force=True)
    print(f"ingest: {counts}", flush=True)

    # ------------------------------------------------- manifest + slot table
    man = ingest.assemble_manifest(ledger)
    man_path = cube.with_suffix(".frames.parquet")
    tables.write_table(man, man_path, required=naming.FRAME_MANIFEST_COLUMNS)
    print(f"frame manifest -> {man_path}  ({len(man)} rows)")

    slots = cadence.match_slots(have, hv.start, hv.end)
    slot_path = cube.with_suffix(".slots.parquet")
    tables.write_table(slots, slot_path)
    gaps = cadence.gap_runs(slots)
    print(f"slot table     -> {slot_path}  "
          f"({int(slots['present'].sum())} of {len(slots)} slots filled, "
          f"{len(gaps)} gaps over a day)")

    write_manifest(cube.with_suffix(".manifest.json"), build_manifest(
        step="W1", outputs=[cube, man_path, slot_path],
        inputs=[snap_dir / "archive_index_304fits.parquet"],
        params={"n_frames": int(len(man)),
                "n_listed": int(len(rows)),
                "n_missing_from_mirror": int(missing),
                "quiet_sun_reference": "working grid median over |lat| <= "
                                       f"{cfg.grid['analysis_lat_limit']}",
                "era_counts": man["era"].value_counts().to_dict() if len(man) else {},
                "qc_flag_counts": (
                    pd.Series([f for fl in man["qc_flags"] for f in fl]).value_counts().to_dict()
                    if len(man) else {}),
                }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
