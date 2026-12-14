#!/usr/bin/env python
"""W2 stage 2: the observer ephemeris table and the geometry cube.

Builds, for every frame in the W1 manifest:

  * ``observers.parquet`` -- THE PRODUCT OF RECORD.  Sub-observer Carrington
    longitude, latitude and heliocentric distance for Earth/SDO, STEREO-A and
    STEREO-B.  Nine numbers per frame, from which everything else follows.
  * ``geom_0p4.zarr``     -- derived: ``mu`` (cos emission angle to the best
    placed observer) and ``winner`` (which observer that is), on the same
    grid, time axis and chunking as the data cube so W3 can regress one on the
    other directly.

OFFLINE AND DETERMINISTIC.  Everything here comes from the mirrored SPICE
kernels and sunpy's Carrington convention; nothing touches the network.  JPL
Horizons is the independent cross-check and runs in ``verify_w2.py``, outside
the build path, so an unattended run cannot stall on a web service.

RUNS UNATTENDED.  ``--detach`` / ``--status`` as everywhere else, and each
completed frame appends one fsync'd ledger line keyed on the GEOMETRY SECTION
HASH, so a hard kill costs one frame and an unrelated config edit in a later
workstream does not declare the cube stale.

    python pipelines/build_geometry.py --detach
    python pipelines/build_geometry.py --status
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from stereo_butterflai.config import (GEOMETRY_SECTIONS, load_config,       # noqa: E402
                                      section_hash)
from stereo_butterflai.geometry import emission, ephemeris                  # noqa: E402
from stereo_butterflai.harvest import runner                                # noqa: E402
from stereo_butterflai.io import store, tables                              # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest     # noqa: E402
from stereo_butterflai.runstate import append_ledger, read_ledger           # noqa: E402

STAGE = "geometry"
PREFIX = "w2"
LEDGER = ".geometry_done.jsonl"

OBS_KEY = {"Earth": "earth", "STEREO-A": "stereoa", "STEREO-B": "stereob"}


def geometry_dir():
    return load_config().path("data_root") / "geometry"


def frames_path():
    return load_config().path("cubes") / "euv304_harvest_0p4.frames.parquet"


def build_observers(times, out: Path) -> pd.DataFrame:
    """Ephemeris for every frame, long and wide, written atomically."""
    long = ephemeris.spice_states(times)
    tables.write_table(long, out, required=ephemeris.OBSERVER_COLUMNS)
    return long


def wide_from_long(long: pd.DataFrame) -> pd.DataFrame:
    w = long.pivot(index="t_obs", columns="observer",
                   values=["carr_lon", "carr_lat", "r_au"])
    w.columns = [f"{a}_{OBS_KEY[b]}" for a, b in w.columns]
    return w.reset_index()


def states_for(row: pd.Series) -> dict[str, tuple[float, float, float]]:
    out = {}
    for name, key in OBS_KEY.items():
        out[name] = (float(row.get(f"carr_lon_{key}", np.nan)),
                     float(row.get(f"carr_lat_{key}", np.nan)),
                     float(row.get(f"r_au_{key}", np.nan)))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--wait", action="store_true")
    ap.add_argument("--limit", type=int, default=0, help="first N frames (smoke test)")
    ap.add_argument("--no-cube", action="store_true",
                    help="ephemeris table only; skip the derived cube")
    a = ap.parse_args()

    if a.status:
        return runner.print_status(STAGE)
    if a.wait:
        return runner.wait_for(STAGE)
    if a.detach and not runner.is_detached_child():
        runner.detach(STAGE, prefix=PREFIX,
                      status_cmd="python pipelines/build_geometry.py --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    cfg = load_config()
    gdir = geometry_dir()
    gdir.mkdir(parents=True, exist_ok=True)
    ghash = section_hash(cfg.raw, GEOMETRY_SECTIONS)

    # t_obs comes from the W1 manifest and is NEVER re-derived from a filename
    # (W1's closing instruction; defect D2 is that the time exists only there).
    frames = tables.read_table(frames_path(), required=["t_obs", "frame_index"])
    frames = frames.sort_values("frame_index").reset_index(drop=True)
    if a.limit:
        frames = frames.head(a.limit)
    times = pd.DatetimeIndex(pd.to_datetime(frames["t_obs"], utc=True))
    print(f"{len(frames)} frames, {times.min()} .. {times.max()}", flush=True)

    # ----------------------------------------------------- ephemeris table
    obs_path = gdir / "observers.parquet"
    if obs_path.exists() and not a.limit:
        long = tables.read_table(obs_path, required=ephemeris.OBSERVER_COLUMNS)
        if len(long) == len(frames) * len(cfg.geometry["observers"]):
            print(f"ephemeris table already complete: {obs_path}", flush=True)
        else:
            long = build_observers(times, obs_path)
    else:
        print("computing ephemeris from the mirrored SPICE kernels...", flush=True)
        long = build_observers(times, obs_path)
    wide = wide_from_long(long)
    print(f"ephemeris -> {obs_path}  ({len(long)} rows)", flush=True)

    for name, key in OBS_KEY.items():
        n_ok = int(np.isfinite(wide[f"carr_lon_{key}"]).sum())
        print(f"  {name:9s} {n_ok}/{len(wide)} frames with a position", flush=True)

    # ----------------------------------------------------- the derived cube
    if a.no_cube:
        return 0

    cube = gdir / "geom_0p4.zarr"
    ledger = gdir / LEDGER
    if not cube.exists():
        store.create_geometry_cube(cube, times)
        print(f"created {cube}", flush=True)

    done = read_ledger(ledger, ghash)
    todo = [i for i in range(len(frames)) if str(i) not in done]
    print(f"{len(done)} frames already in the ledger, {len(todo)} to write", flush=True)

    if todo:
        root = store.open_geometry_root(cube)      # once, not 2928 times
        with runner.Runner(STAGE, total=len(todo), prefix=PREFIX) as run:
            for n, i in enumerate(todo):
                if run.stopping:
                    break
                st = states_for(wide.iloc[i])
                mu, win = emission.mu_and_winner(st)
                store.write_geometry_frame(cube, i, mu, win, root=root)
                append_ledger(ledger, {
                    "ok": True, "path": str(i), "frame_index": int(i),
                    "t_obs": times[i].isoformat(), "work_hash": ghash,
                    "nobody_cells": int((win == emission.NOBODY).sum()),
                    "mu_median": float(np.nanmedian(mu)),
                })
                run.progress(done=1)
                if n % 200 == 0:
                    run.log(f"  frame {i} / {len(frames)}")

    man = build_manifest(
        step="W2",
        inputs=[frames_path()],
        outputs=[obs_path, cube],
        params={
            "geometry_section_hash": ghash,
            "n_frames": int(len(frames)),
            "observers": list(cfg.geometry["observers"]),
            "carrington_source": cfg.geometry["carrington_source"],
            "ephemeris_source": cfg.geometry["ephemeris_source"],
            "note": ("observers.parquet is the product of record; the cube is "
                     "derived and reproducible from it by "
                     "geometry.emission.nearest_mu / winner_map."),
        })
    out = write_manifest(gdir / "geometry.manifest.json", man)
    print(f"manifest -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
