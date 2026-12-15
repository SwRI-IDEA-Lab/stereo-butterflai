#!/usr/bin/env python
"""W4 stage 3: assemble the detection shards into the catalogue.

Assembly filters the ledger on THE STAGE'S OWN work hash, supplied by one
function the pipeline cannot override (``_w4_common.work_hash_w4``).  That is
the structural fix from W2 section 8, where the writer and the reader of a
ledger computed the hash separately, drifted, and silently produced a zero-row
manifest with nothing going red.  Here a zero-row catalogue is an error, not a
file.

Each shard is re-hashed against its ledger row before it is read, so a
half-written shard from a hard kill is caught rather than averaged in.

The schema is validated ON WRITE (``catalog/schema.validate``), which refuses
a catalogue whose ``licensed`` flags disagree with the pre-registered ladder
or whose ``primary`` selects anything other than exactly one cell.

    python pipelines/build_catalogue.py
    python pipelines/build_catalogue.py --split all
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

from stereo_butterflai.catalog import schema                               # noqa: E402
from stereo_butterflai.config import load_config                           # noqa: E402
from stereo_butterflai.io import tables                                    # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402
from stereo_butterflai.runstate import read_ledger                         # noqa: E402

from _w4_common import (catalog_dir, condq_cube_path, detect_dir,          # noqa: E402
                        excluded_cells, licensed_cells, object_shard_dir,
                        primary_cell, quantile_model_path_w4, work_hash_w4)
from detect_frames import ledger_path, shard_path                          # noqa: E402


def catalogue_path(split: str) -> Path:
    return catalog_dir() / f"detections_w4_{split}.parquet"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--split", choices=("parity", "all"), default="parity")
    a = ap.parse_args()

    cfg = load_config()
    whash = work_hash_w4()
    lic, exc, pri = licensed_cells(), excluded_cells(), primary_cell()

    led = ledger_path(a.split)
    done = read_ledger(led, whash)
    if not done:
        raise SystemExit(
            f"no ledger rows under the current work hash {whash[:16]}; "
            f"run pipelines/detect_frames.py --split {a.split} first")
    print(f"W4 stage 3: assembling the catalogue ({a.split})")
    print(f"  work hash  {whash[:16]}")
    print(f"  {len(done)} frames carry a current ledger row")

    frames, bad_hash, missing = [], [], []
    for key, row in sorted(done.items(), key=lambda kv: int(kv[0])):
        i = int(row["frame_index"])
        sp = shard_path(a.split, i)
        if not sp.exists():
            missing.append(i)
            continue
        got = hashlib.sha256(sp.read_bytes()).hexdigest()
        if got != row.get("sha256"):
            bad_hash.append(i)
            continue
        frames.append(pd.read_parquet(sp))

    print(f"  {len(frames)} shards read, {len(missing)} missing, "
          f"{len(bad_hash)} failed their sha256")
    if bad_hash:
        raise SystemExit(
            f"{len(bad_hash)} shards do not match their ledger sha256 "
            f"(e.g. frame {bad_hash[0]}); a half-written shard from a hard "
            f"kill must be redone, not averaged in")
    if not frames:
        raise SystemExit("no shards to assemble")

    cat = pd.concat(frames, ignore_index=True)
    cat = schema.stamp(cat, detector="baseline", eps_split=a.split,
                       primary=pri, licensed_cells=lic)
    cat = cat[list(schema.COLUMNS)]
    cat["frame_index"] = cat["frame_index"].astype("int64")
    cat["rotation"] = cat["rotation"].astype("int64")
    cat["n_pixels"] = cat["n_pixels"].astype("int64")

    schema.validate(cat, licensed_cells=lic, excluded_cells=exc, primary=pri)

    out = catalogue_path(a.split)
    tables.write_table(cat, out, required=schema.COLUMNS)
    print(f"\n{len(cat)} detections -> {out}")

    print(f"\n  per cell ({len(cat.frame_index.unique())} frames, "
          f"{cat.rotation.nunique()} Carrington rotations):")
    print(f"    {'cell':>14s} {'licensed':>9s} {'N':>8s} {'per frame':>10s} "
          f"{'median area':>12s} {'p90 area':>9s} {'eps-flat':>9s}")
    nfr = cat.frame_index.nunique()
    for (r, f), g in cat.groupby(["rung", "min_area_deg2"]):
        print(f"    {r:5.1f}x/{f:4.0f}deg2 {str(bool(g.licensed.iloc[0])):>9s} "
              f"{len(g):8d} {len(g) / nfr:10.1f} "
              f"{g.area_deg2.median():12.1f} {g.area_deg2.quantile(0.9):9.1f} "
              f"{100 * g.eps_extrapolated_frac.mean():8.2f}%")

    p = cat[cat.primary]
    print(f"\n  PRIMARY cell {pri['rung']}x / {pri['min_area_deg2']:.0f} deg2 "
          f"({pri['detector']}, {pri['eps_split']} epsilon): {len(p)} objects")
    print(f"    {len(p) / nfr:.1f} per frame, median area "
          f"{p.area_deg2.median():.1f} deg2, |lat| p90 "
          f"{p.lat.abs().quantile(0.9):.1f} deg")
    strad = int(cat[cat.primary].straddles_seam.sum())
    print(f"    {strad} objects straddle Carrington 0/360 "
          f"({100 * strad / max(len(p), 1):.2f}%) -- these are the objects "
          f"constant padding would split")

    write_manifest(catalog_dir() / f"detections_w4_{a.split}.manifest.json",
                   build_manifest(
        step="W4",
        inputs=[condq_cube_path(a.split),
                *[quantile_model_path_w4(n) for n in
                  (("even", "odd") if a.split == "parity" else ("all",))]],
        outputs=[out],
        params={"detect_section_hash": whash,
                "n_detections": int(len(cat)),
                "n_frames": int(nfr),
                "n_rotations": int(cat.rotation.nunique()),
                "detector": "baseline", "eps_split": a.split,
                "primary": pri,
                "licensed_cells": [[float(x), float(y)] for x, y in lic],
                "excluded_cells": [[float(x), float(y)] for x, y in exc],
                "n_primary": int(len(p)),
                "n_straddling_primary": strad,
                "note": "One row per (frame, cell, object).  `licensed` is "
                        "False for 1.6x/4deg2, which failed the W3b gate at "
                        "1.60 sigma: kept so the restriction stays auditable, "
                        "flagged so no statistic defaults to it.  Nothing is "
                        "filtered on a KMAS match or its absence (hard "
                        "rule 8); W4 does not read KMAS at all."}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
