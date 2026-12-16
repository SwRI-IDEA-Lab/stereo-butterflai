#!/usr/bin/env python
"""W4 stage 2: detect on the conditioned_q cube, at every ladder cell.

THE DETECTION RULE DOES NOT CHANGE.  That is the whole point of PI decision
D1: ``detect/baseline.py`` is literally the detector the W3b gate was run on,
so the gate's verdict transfers to this catalogue verbatim.  ``verify_w4.py``
proves it rather than asserting it, by reproducing W3b's own object counts
frame by frame.  What W4 adds is everything AROUND the rule -- the wedge mask,
per-object attributes, QC, provenance and resumability.

SIX CELLS, FIVE OF THEM LICENSED.  The ladder x area-floor grid is detected in
full and each row carries ``licensed``.  1.6x / 4 deg2 failed the W3b gate at
1.60 sigma and is written with ``licensed = False`` -- not deleted, because
deleting it would make the restriction invisible in the product and
unauditable in W8.  No statistic may default to it.

THRESHOLDS ARE MEASURED PER FRAME, NEVER ASSUMED.  ``reference=None`` makes
``threshold_level`` take the field's own band median (defect D17): epsilon is
normalised at disk centre, not at the band median, so the conditioned_q level
is ~0.93 and emphatically not 1.0.  The pre-registered POLICY transfers; the
number does not.

Resumable per frame: a hard kill costs one frame.

    python pipelines/detect_frames.py --detach
    python pipelines/detect_frames.py --status
"""

from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai.config import load_config                           # noqa: E402
from stereo_butterflai.detect import adaptive, attributes, baseline, qc    # noqa: E402
from stereo_butterflai.harvest import runner                               # noqa: E402
from stereo_butterflai.io import store, tables                             # noqa: E402
from stereo_butterflai.photometry import condition                         # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402
from stereo_butterflai.runstate import append_ledger, read_ledger          # noqa: E402

from _w3_common import (cube_path, geometry_cube_path, science_frames)     # noqa: E402
from _w4_common import (PREFIX, cells_for, condq_cube_path, detect_dir,   # noqa: E402
                        is_licensed_for, object_shard_dir, primary_for,
                        work_hash_for)
from condition_cube import observer_wide, states_of                        # noqa: E402
from condition_cube_q import _rotation_of                                  # noqa: E402

STAGE = "detect"


def ledger_path(split: str, detector: str = "baseline") -> Path:
    tag = "" if detector == "baseline" else f"{detector}_"
    return detect_dir() / f".detect_{tag}{split}_done.jsonl"


def shard_path(split: str, frame_index: int,
               detector: str = "baseline") -> Path:
    """The baseline's shard names are UNCHANGED, on purpose.

    The promotion adds a detector; it must not rename 2446 files that another
    manifest already records by name.
    """
    tag = "" if detector == "baseline" else f"{detector}_"
    return object_shard_dir() / f"obj_{tag}{split}_{frame_index:05d}.parquet"


def detect_one_frame(contrast: np.ndarray, mu: np.ndarray, winner: np.ndarray,
                     extrap: np.ndarray, cov: np.ndarray, cells, cfg_qc,
                     detector: str = "baseline", band: float = 60.0
                     ) -> tuple[pd.DataFrame, dict]:
    """Every cell's objects for one frame, with attributes and QC.

    ``detector`` selects the THRESHOLD POLICY and nothing else.  Both paths
    end in ``baseline.detect``'s morphology -- the doubling, the closing, the
    opening, the labelling, the undoubling and the cos(lat) area floor -- so
    the two catalogues differ by where the level sits and by nothing else.
    That is what makes the gate comparison in W4 S9 attributable.
    """
    rows, per_cell = [], {}
    for rung, floor in cells:
        if detector == "baseline":
            labels, areas = baseline.detect(contrast, float(rung), float(floor),
                                            reference=None)
            level = baseline.threshold_level(contrast, float(rung),
                                             reference=None)
        else:
            labels, areas, level = adaptive.detect_adaptive(
                contrast, float(rung), float(floor), lat_limit=band)
        att = attributes.measure(labels, areas, contrast=contrast, mu=mu,
                                 winner=winner, eps_extrapolated=extrap,
                                 coverage=cov)
        n = len(areas)
        per_cell[(rung, floor)] = {"n": n, "level": float(level),
                                   "flags": qc.frame_qc(areas, cfg_qc)}
        if n:
            d = pd.DataFrame(att)
            d.insert(0, "rung", float(rung))
            d.insert(1, "min_area_deg2", float(floor))
            d.insert(2, "licensed",
                     bool(is_licensed_for(detector, rung, floor)))
            rows.append(d)
    out = (pd.concat(rows, ignore_index=True) if rows
           else pd.DataFrame(columns=["rung", "min_area_deg2", "licensed",
                                      *attributes.COLUMNS]))
    return out, per_cell


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--split", choices=("parity", "all"), default="parity",
                    help="which conditioned_q cube to detect on")
    ap.add_argument("--detector", choices=("baseline", "adaptive"),
                    default="baseline",
                    help="baseline = multiple of the band median; adaptive = "
                         "mu + k*sigma, promoted by stage 5's gate")
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()

    tag = "" if a.detector == "baseline" else f"{a.detector}_"
    stage = f"{STAGE}_{tag}{a.split}"
    if a.status:
        return runner.print_status(stage)
    if a.detach and not runner.is_detached_child():
        runner.detach(stage, prefix=PREFIX,
                      status_cmd=f"python pipelines/detect_frames.py "
                                 f"--detector {a.detector} "
                                 f"--split {a.split} --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    cfg = load_config()
    whash = work_hash_for(a.detector)
    cells = cells_for(a.detector)
    prim = primary_for(a.detector)
    pkey = (prim["rung"], prim["min_area_deg2"])
    band = float(cfg.preregistered.detection["upgrade"]["stat_band_deg"])
    cfg_qc = cfg.detect["qc"]
    unit = "x" if a.detector == "baseline" else ""

    print("W4 stage 2: detection on the brightness-dependent conditioned field")
    print(f"  detector   {a.detector}"
          + ("" if a.detector == "baseline"
             else f"  (PROMOTED by stage 5: 6/6 gate cells, 6/6 recovery)"))
    print(f"  split      {a.split}")
    print(f"  work hash  {whash[:16]}")
    print(f"  primary    {prim['rung']}{unit} / {prim['min_area_deg2']:.0f} deg2")
    print(f"  cells      " + ",  ".join(
        f"{r}{unit}/{f:.0f}deg2"
        f"{'' if is_licensed_for(a.detector, r, f) else ' (NOT licensed)'}"
        for r, f in cells))

    cube = store.open_cube(condq_cube_path(a.split))
    raw = store.open_cube(cube_path())
    geom = store.open_cube(geometry_cube_path())
    wide = observer_wide()
    sci = science_frames()
    if a.limit:
        sci = sci.iloc[np.linspace(0, len(sci) - 1, a.limit).round().astype(int)]

    ledger = ledger_path(a.split, a.detector)
    done = read_ledger(ledger, whash)
    todo = [r for _, r in sci.iterrows() if str(int(r.frame_index)) not in done]
    print(f"  {len(sci)} science frames, {len(done)} already detected, "
          f"{len(todo)} to do", flush=True)

    if todo:
        with runner.Runner(stage, total=len(todo), prefix=PREFIX) as run:
            for k, r in enumerate(todo):
                if run.stopping:
                    break
                i = int(r.frame_index)
                try:
                    c = cube.contrast.isel(time=i).values.astype("float64")
                    extrap = cube.eps_extrapolated.isel(time=i).values
                    cov = cube.coverage.isel(time=i).values
                    killed, wedged = 0, False
                    if bool(r.one_observer):
                        frame = raw.euv304.isel(time=i).values
                        row = wide[wide.t_obs == r.t_obs]
                        if row.empty:
                            raise ValueError("no ephemeris row for a flagged frame")
                        st = states_of(row.iloc[0])
                        mu, winner, info = condition.frame_geometry(
                            st, frame, one_observer=True,
                            rule=cfg.preregistered.winner_rule)
                        # W3 decision D2: mask the wedge, keep the frame, with
                        # THIS frame's own measured cutoff -- there is no
                        # single cutoff (W2 section 5).
                        mask = qc.wedge_mask(st, missing=info["missing"],
                                             cutoff_deg=info["cutoff_deg"])
                        c, killed = qc.apply_wedge(c, mask)
                        wedged = True
                    else:
                        mu = geom.mu.isel(time=i).values
                        winner = geom.winner.isel(time=i).values

                    objs, per_cell = detect_one_frame(
                        c, mu, winner, extrap, cov, cells, cfg_qc,
                        detector=a.detector, band=band)
                    objs.insert(0, "frame_index", i)
                    objs.insert(1, "t_obs", r.t_obs)
                    objs.insert(2, "rotation", _rotation_of(r))

                    sp = shard_path(a.split, i, a.detector)
                    tables.write_table(objs, sp)
                    sha = hashlib.sha256(sp.read_bytes()).hexdigest()
                except Exception as exc:                        # noqa: BLE001
                    run.log(f"  frame {i} FAILED: {exc}")
                    append_ledger(ledger, {"ok": False, "path": str(i),
                                           "frame_index": i, "error": str(exc),
                                           "work_hash": whash})
                    run.progress(failed=1)
                    continue

                flags = sorted({f for v in per_cell.values() for f in v["flags"]})
                if wedged:
                    flags.append("wedge_masked")
                append_ledger(ledger, {
                    "ok": True, "path": str(i), "frame_index": i,
                    "t_obs": r.t_obs.isoformat(), "rotation": _rotation_of(r),
                    "shard": sp.name, "sha256": sha,
                    "n_objects": int(len(objs)),
                    "n_primary": int(per_cell[pkey]["n"]),
                    "level_primary": float(per_cell[pkey]["level"]),
                    "wedge_finite_masked": int(killed),
                    "qc_flags": flags,
                    "work_hash": whash})
                run.progress(done=1)
                if k % 200 == 0:
                    run.log(f"  frame {i}  {len(objs)} object rows, "
                            f"{per_cell[pkey]['n']} at the primary cell, "
                            f"threshold {per_cell[pkey]['level']:.3f}")

    rows = pd.DataFrame(list(read_ledger(ledger, whash).values()))
    print(f"\n{len(rows)} frames detected -> {object_shard_dir()}")
    if len(rows):
        print(f"  {int(rows.n_objects.sum())} object rows over all six cells")
        print(f"  primary cell ({prim['rung']}{unit} / "
              f"{prim['min_area_deg2']:.0f} deg2): "
              f"{int(rows.n_primary.sum())} objects, "
              f"{rows.n_primary.mean():.1f} per frame "
              f"(median {rows.n_primary.median():.0f})")
        print(f"  per-frame threshold on the conditioned field: median "
              f"{rows.level_primary.median():.3f}, range "
              f"{rows.level_primary.min():.3f}-{rows.level_primary.max():.3f}")
        flagged = rows[rows.qc_flags.apply(len) > 0]
        print(f"  {len(flagged)} frames carry a QC flag (flagged, never dropped)")
        if len(flagged):
            from collections import Counter
            cnt = Counter(f for v in flagged.qc_flags for f in v)
            for f, n in cnt.most_common():
                print(f"      {f:22s} {n}")
        wk = rows[rows.wedge_finite_masked > 0]
        for _, w in wk.iterrows():
            print(f"  wedge mask removed {int(w.wedge_finite_masked)} FINITE "
                  f"pixels on {w.t_obs[:10]} -- a region no observer imaged")

    write_manifest(detect_dir() / f"detect_{tag}{a.split}.manifest.json",
                   build_manifest(
        step="W4",
        inputs=[condq_cube_path(a.split), geometry_cube_path()],
        outputs=[object_shard_dir()],
        params={"detect_section_hash": whash, "n_frames": int(len(rows)),
                "eps_split": a.split, "detector": a.detector,
                "cells": [[float(r_), float(f_)] for r_, f_ in cells],
                "licensed": [[float(r_), float(f_)] for r_, f_ in cells
                             if is_licensed_for(a.detector, r_, f_)],
                "n_object_rows": int(rows.n_objects.sum()) if len(rows) else 0,
                "note": "The detection RULE is unchanged from the detector the "
                        "W3b gate was run on, so the gate's verdict transfers "
                        "verbatim; verify_w4.py reproduces W3b's own object "
                        "counts frame by frame rather than asserting it."}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
