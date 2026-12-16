#!/usr/bin/env python
"""W5 stage 1: materialise the label maps the tracker needs.

WHY THIS STAGE EXISTS.  The W4 catalogue carries centroids, bounding boxes and
areas -- not pixel masks.  W5's association is footprint overlap (the canonical
solar rule, DeForest et al. 2007) and W6's KMAS cross-link is footprint
containment, so both need the label map.  W4's benchmark re-detected every
frame it looked at; W5 would have to re-detect once per frame pair per track
set, eighteen times over, so the maps are materialised once here.

THE DETECTION RULE DOES NOT CHANGE.  This stage calls exactly the functions
``detect_frames.py`` called -- ``baseline.detect`` with ``reference=None``, or
``adaptive.detect_adaptive`` -- behind exactly the same wedge mask for the
three one-observer frames.  ``verify_w5.py`` re-derives a sample and compares
the cube bitwise, and compares every frame's object count against W4's own
shards, so the cube cannot drift from the catalogue it is supposed to describe.

IT KEYS ON W4's HASH, NOT W5's -- defect **D23**.  This stage reads the ladder
and the detector and nothing in ``preregistered.tracker``.  Keying it on
``work_hash_track()`` would mean that editing the gap horizon declared 2446
correct label maps stale: a stage keyed on sections it does not read, reporting
correct products as missing.

THE EXCLUDED CELL IS NOT MATERIALISED.  1.6x / 4 deg2 failed W3b's gate at
1.60 sigma and no statistic may default to it.  It stays in the W4 catalogue
with ``licensed = False``, where the restriction is visible and auditable; not
building its footprints is the surest way for it not to reach a track.

Resumable per frame: a hard kill costs one frame.

    python pipelines/build_label_cube.py --detector baseline --detach
    python pipelines/build_label_cube.py --status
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
from stereo_butterflai.detect import adaptive, baseline, qc                # noqa: E402
from stereo_butterflai.harvest import runner                               # noqa: E402
from stereo_butterflai.io import store                                     # noqa: E402
from stereo_butterflai.photometry import condition                         # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402
from stereo_butterflai.runstate import append_ledger, read_ledger          # noqa: E402

from _w3_common import cube_path, geometry_cube_path, science_frames       # noqa: E402
from _w4_common import condq_cube_path                                     # noqa: E402
from _w5_common import (PREFIX, cell_key, cells_for_cube, label_cube_path, # noqa: E402
                        track_dir, work_hash_for)
from condition_cube import observer_wide, states_of                        # noqa: E402

STAGE = "labels"


def ledger_path(detector: str, split: str) -> Path:
    return track_dir() / f".labels_{detector}_{split}_done.jsonl"


def labels_for_frame(contrast: np.ndarray, cells, detector: str,
                     band: float) -> list[np.ndarray]:
    """One label map per cell, from the SAME detector W4 ran.

    ``detector`` selects the THRESHOLD POLICY and nothing else: both paths end
    in ``baseline.detect``'s morphology -- the doubling, the closing, the
    opening, the labelling, the undoubling and the cos(lat) area floor -- so a
    difference between the two catalogues' tracks is attributable to the
    threshold and to nothing else.
    """
    out = []
    for rung, floor in cells:
        if detector == "baseline":
            labels, _ = baseline.detect(contrast, float(rung), float(floor),
                                        reference=None)
        else:
            labels, _, _ = adaptive.detect_adaptive(
                contrast, float(rung), float(floor), lat_limit=band)
        out.append(labels)
    return out


def field_for_frame(cube, raw, wide, cfg, i: int, row) -> np.ndarray:
    """The conditioned field the detector sees, wedge mask and all.

    Factored out so ``verify_w5.py`` can re-detect a frame through THIS code
    path rather than a second copy of it.  A second copy would be free to
    drift, and the check would then be testing the copy.
    """
    c = cube.contrast.isel(time=i).values.astype("float64")
    if not bool(row.one_observer):
        return c
    # W3 decision D2: mask the wedge, keep the frame, with THIS frame's own
    # measured cutoff -- there is no single cutoff (W2 section 5).  Identical
    # to W4's path, because a different mask here would make the footprints
    # disagree with the catalogue.
    frame = raw.euv304.isel(time=i).values
    r = wide[wide.t_obs == row.t_obs]
    if r.empty:
        raise ValueError("no ephemeris row for a flagged frame")
    st = states_of(r.iloc[0])
    _, _, info = condition.frame_geometry(st, frame, one_observer=True,
                                          rule=cfg.preregistered.winner_rule)
    mask = qc.wedge_mask(st, missing=info["missing"],
                         cutoff_deg=info["cutoff_deg"])
    return qc.apply_wedge(c, mask)[0]


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--detector", choices=("baseline", "adaptive"),
                    default="baseline")
    ap.add_argument("--split", choices=("parity", "all"), default="parity")
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()

    stage = f"{STAGE}_{a.detector}_{a.split}"
    if a.status:
        return runner.print_status(stage)
    if a.detach and not runner.is_detached_child():
        runner.detach(stage, prefix=PREFIX,
                      status_cmd=f"python pipelines/build_label_cube.py "
                                 f"--detector {a.detector} --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    cfg = load_config()
    whash = work_hash_for(a.detector)
    cells = cells_for_cube(a.detector)
    keys = [cell_key(a.detector, r, f) for r, f in cells]
    band = float(cfg.preregistered.detection["upgrade"]["stat_band_deg"])
    unit = "x" if a.detector == "baseline" else ""

    print("W5 stage 1: the label cube the tracker associates on")
    print(f"  detector   {a.detector}")
    print(f"  work hash  {whash[:16]}   (W4's, NOT W5's -- defect D23)")
    print(f"  cells      " + ",  ".join(
        f"{r}{unit}/{f:.0f}deg2" for r, f in cells))

    cube = store.open_cube(condq_cube_path(a.split))
    raw = store.open_cube(cube_path())
    geom = store.open_cube(geometry_cube_path())
    wide = observer_wide()
    sci = science_frames().reset_index(drop=True)
    if a.limit:
        sci = sci.iloc[np.linspace(0, len(sci) - 1, a.limit)
                       .round().astype(int)].reset_index(drop=True)

    out = label_cube_path(a.detector, a.split)
    if not out.exists():
        store.create_label_cube(out, pd.to_datetime(sci["t_obs"]).to_numpy(),
                                keys, detector=a.detector, detect_hash=whash)
        print(f"  created    {out}")
    root = store.open_label_root(out)

    ledger = ledger_path(a.detector, a.split)
    done = read_ledger(ledger, whash)
    todo = [(p, r) for p, r in sci.iterrows() if str(int(p)) not in done]
    print(f"  {len(sci)} science frames, {len(done)} already built, "
          f"{len(todo)} to do", flush=True)

    if todo:
        with runner.Runner(stage, total=len(todo), prefix=PREFIX) as run:
            for k, (pos, r) in enumerate(todo):
                if run.stopping:
                    break
                i = int(r.frame_index)
                try:
                    c = field_for_frame(cube, raw, wide, cfg, i, r)
                    labs = labels_for_frame(c, cells, a.detector, band)
                    for ci, lab in enumerate(labs):
                        store.write_label_frame(out, int(pos), ci, lab,
                                                root=root)
                    counts = [int(l.max()) for l in labs]
                except Exception as exc:                        # noqa: BLE001
                    run.log(f"  frame {i} FAILED: {exc}")
                    append_ledger(ledger, {"ok": False, "path": str(int(pos)),
                                           "frame_index": i, "error": str(exc),
                                           "work_hash": whash})
                    run.progress(failed=1)
                    continue

                append_ledger(ledger, {
                    "ok": True, "path": str(int(pos)), "pos": int(pos),
                    "frame_index": i, "t_obs": r.t_obs.isoformat(),
                    "n_objects": counts, "work_hash": whash})
                run.progress(done=1)
                if k % 200 == 0:
                    run.log(f"  pos {int(pos)} (frame {i})  objects per cell "
                            f"{counts}")

    rows = pd.DataFrame(list(read_ledger(ledger, whash).values()))
    print(f"\n{len(rows)} frames -> {out}")
    if len(rows):
        counts = np.array([r for r in rows.n_objects])
        for ci, key in enumerate(keys):
            print(f"  {key:10s} {counts[:, ci].sum():7d} objects, "
                  f"{counts[:, ci].mean():6.1f} per frame")
        size = sum(f.stat().st_size for f in out.rglob("*") if f.is_file())
        print(f"  on disk    {size / 1e9:.2f} GB")

    write_manifest(track_dir() / f"labels_{a.detector}_{a.split}.manifest.json",
                   build_manifest(
        step="W5",
        inputs=[condq_cube_path(a.split), geometry_cube_path()],
        outputs=[out],
        params={"detect_section_hash": whash, "detector": a.detector,
                "eps_split": a.split, "n_frames": int(len(rows)),
                "cells": [[float(r_), float(f_)] for r_, f_ in cells],
                "cell_keys": keys,
                "note": "Label maps re-derived with the SAME detector W4 ran, "
                        "so the footprints describe the catalogue they will be "
                        "joined to.  Keyed on W4's detect hash, not W5's "
                        "tracker hash: this stage reads the ladder, not the "
                        "tracker (defect D23)."}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
