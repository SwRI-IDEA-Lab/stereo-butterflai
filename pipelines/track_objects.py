#!/usr/bin/env python
"""W5 stage 2: association and the lineage graph, for every track set.

OUTLINE section 4: *"association is already measured as easy; lineage is the
work."*  This stage does both, and writes the GRAPH -- not tracks.  Tracks are
views of the graph under an identity policy (stage 3), so the policy can be
changed, reported and argued about without re-associating anything.

EIGHTEEN TRACK SETS, AND SEVENTEEN EXIST SO THE EIGHTEENTH CAN BE CHECKED:

* the PRODUCT -- the baseline catalogue at 1.9x / 15 deg2, reference law,
  gap 2, exactly what ``preregistered.tracking`` and ``preregistered.tracker``
  name between them;
* the ROTATION-LAW sensitivity, all four pre-registered laws.  OUTLINE
  requires at least three, because a 2025 review states that nest
  identification "is sensitive to the rotation rate assumed".  Here the law is
  used for gap closing only, so the sensitivity is expected to be small --
  which is a result, not a formality;
* the THRESHOLD-LADDER sensitivity, every licensed cell.  Headline A's null is
  about the tracker, and OUTLINE says to report survival across the ladder;
* the GAP-HORIZON sensitivity.  A tracker allowed to bridge a week could
  manufacture survival on its own, so the horizon is reported across
  ``gap_ladder`` rather than asserted;
* the promoted detector's six cells, as a labelled DIAGNOSTIC.  Two
  catalogues with measured and very different blending (0.4674 against 0.1533)
  is how ``docs/notes/fragmentation.md`` gets its answer without implementing
  a splitting rule and without letting a near-side statistic choose a detector
  (hard rule 8, decision D4).

THE NODES CARRY W4's OWN ATTRIBUTES, JOINED AND CHECKED.  The centroid this
stage computes from the label cube is compared against the catalogue's own
``lon``/``lat``/``area_deg2`` before the join is accepted, so the positional
correspondence between label k and catalogue row k is verified per frame
rather than assumed.  A silent mis-join would attach one region's emission
angle to another's track.

Resumable per track set: a hard kill costs the set in flight.

    python pipelines/track_objects.py --detach
    python pipelines/track_objects.py --status
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai.harvest import runner                               # noqa: E402
from stereo_butterflai.io import store, tables                             # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402
from stereo_butterflai.runstate import append_ledger, read_ledger          # noqa: E402
from stereo_butterflai.track import lineage                                # noqa: E402

from _w3_common import science_frames                                      # noqa: E402
from _w5_common import (PREFIX, catalogue_path, cell_key, cells_for_cube,  # noqa: E402
                        label_cube_path, set_tag, track_dir, track_sets,
                        tracker, work_hash_for, work_hash_track)

STAGE = "lineage"

#: Columns carried over from the W4 catalogue onto every node.  Each is wanted
#: by a named later workstream: the geometry by W6's mitigation 1 and W9's
#: selection function, the brightness by W6's sunspot-likelihood score, and
#: ``eps_extrapolated_frac`` so W9 can weight or exclude flat-extended pixels.
CARRY = ("rotation", "peak_contrast", "mean_contrast", "mu_centroid",
         "winner_centroid", "mu_mean", "eps_extrapolated_frac",
         "coverage_frac", "straddles_seam", "lon_extent_deg")


def shard_dir() -> Path:
    d = track_dir() / "lineage_shards"
    d.mkdir(parents=True, exist_ok=True)
    return d


def ledger_path() -> Path:
    return track_dir() / ".lineage_done.jsonl"


def cube_is_complete(detector: str, split: str, *, n_frames: int) -> bool:
    """Is stage 1's cube finished -- not merely created?

    EXISTENCE IS NOT COMPLETENESS.  `create_label_cube` writes the zarr
    directory before the first frame goes into it, so a path test says yes
    the moment a build STARTS.  Tracking a half-written cube would read the
    unwritten tail as a Sun with no active regions on it, produce a shard of
    plausible-looking tracks that simply end, and the ledger would then
    record that track set as done.  Nothing downstream could tell.

    So the test is stage 1's own ledger, under stage 1's own work hash:
    every science frame present and accounted for.
    """
    lp = label_cube_path(detector, split)
    if not lp.exists():
        return False
    from build_label_cube import ledger_path as cube_ledger
    done = read_ledger(cube_ledger(detector, split), work_hash_for(detector))
    return len(done) >= n_frames


def join_catalogue(nodes: pd.DataFrame, cat: pd.DataFrame, *,
                   rung: float, floor: float, tol: float = 1e-6
                   ) -> pd.DataFrame:
    """Attach W4's per-object attributes, CHECKING the correspondence.

    ``detect.baseline.detect`` numbers labels 1..n and
    ``detect.attributes.measure`` walks them in that order, so the k-th
    catalogue row for a (frame, cell) is label k.  That is an invariant worth
    relying on and far too cheap to leave unchecked: the centroid recomputed
    from the label cube must equal the catalogue's to floating-point, or the
    join is refused.  Getting it wrong would attach one region's emission
    angle to another's track and nothing downstream would notice.
    """
    c = cat[(cat["rung"] == float(rung))
            & (cat["min_area_deg2"] == float(floor))].copy()
    c = c.sort_values(["frame_index"], kind="stable")
    c["label"] = c.groupby("frame_index").cumcount() + 1
    key = ["frame_index", "label"]
    out = nodes.merge(c[key + ["lon", "lat", "area_deg2", *CARRY]],
                      on=key, how="left", suffixes=("", "_cat"))
    if out[[f"{k}_cat" for k in ("lon", "lat", "area_deg2")]].isna().any().any():
        raise ValueError(
            "a node has no catalogue row: the label cube and the W4 "
            "catalogue disagree about how many objects a frame holds")
    from stereo_butterflai import grid
    dlon = np.abs(grid.lon_delta(out["lon"].to_numpy(),
                                 out["lon_cat"].to_numpy())).max()
    dlat = np.abs(out["lat"] - out["lat_cat"]).max()
    dar = np.abs(out["area_deg2"] - out["area_deg2_cat"]).max()
    if max(dlon, dlat, dar) > tol:
        raise ValueError(
            f"label-to-catalogue join is not aligned: worst |dlon| {dlon:.3e}, "
            f"|dlat| {dlat:.3e}, |darea| {dar:.3e}.  Label k is supposed to be "
            "catalogue row k within a (frame, cell); it is not.")
    return out.drop(columns=[c_ for c_ in out.columns if c_.endswith("_cat")])


def run_one(ts: dict, frames: pd.DataFrame, cubes: dict, cats: dict,
            min_fraction: float, log=print) -> tuple[int, int]:
    det, split = ts["detector"], ts["eps_split"]
    cells = cells_for_cube(det)
    ci = cells.index((ts["rung"], ts["min_area_deg2"]))
    ds = cubes[(det, split)]
    arr = ds["labels"]

    def load(pos: int) -> np.ndarray:
        return arr.isel(time=pos, cell=ci).values

    edges, nodes = lineage.build_lineage(
        load, frames, law=ts["rotation_law"],
        max_gap_frames=int(ts["max_gap_frames"]),
        min_fraction=float(min_fraction))

    nodes = join_catalogue(nodes, cats[(det, split)],
                           rung=ts["rung"], floor=ts["min_area_deg2"])
    for df in (edges, nodes):
        for k in ("detector", "rung", "min_area_deg2", "eps_split",
                  "rotation_law", "max_gap_frames", "role", "primary"):
            df[k] = ts[k]
    tag = set_tag(ts)
    tables.write_table(nodes, shard_dir() / f"nodes_{tag}.parquet")
    tables.write_table(edges, shard_dir() / f"edges_{tag}.parquet")
    return len(nodes), len(edges)


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--only", default="", help="run one track set by tag")
    a = ap.parse_args()

    if a.status:
        return runner.print_status(STAGE)
    if a.detach and not runner.is_detached_child():
        runner.detach(STAGE, prefix=PREFIX,
                      status_cmd="python pipelines/track_objects.py --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    trkr = tracker()
    whash = work_hash_track()
    sets = [t for t in track_sets() if not a.only or set_tag(t) == a.only]
    frames = science_frames().reset_index(drop=True)[["frame_index", "t_obs"]]

    print("W5 stage 2: association and the lineage graph")
    print(f"  work hash  {whash[:16]}   (W5's tracker hash)")
    print(f"  rule       {trkr['rule']}, overlap in {trkr['overlap_measure']}")
    print(f"  merge/split fraction {trkr['merge_split_min_fraction']}")
    print(f"  {len(sets)} track sets over {len(frames)} science frames")

    # A MISSING CUBE SKIPS ITS TRACK SETS, IT DOES NOT ABORT THE STAGE.
    # The product of record is the baseline; the promoted detector's six
    # sets are diagnostic.  Refusing to build the product because a
    # diagnostic input is still being written would make the stage depend on
    # the order two independent stage-1 passes happen to finish in -- and the
    # ledger means the skipped sets are simply picked up on the next run.
    cubes, cats, missing = {}, {}, {}
    for t in sets:
        k = (t["detector"], t["eps_split"])
        if k in cubes or k in missing:
            continue
        lp = label_cube_path(*k)
        if not cube_is_complete(*k, n_frames=len(frames)):
            missing[k] = lp
            continue
        cubes[k] = store.open_cube(lp)
        cats[k] = pd.read_parquet(catalogue_path(*k))
    if missing:
        for k, lp in missing.items():
            n_skip = sum(1 for t in sets
                         if (t["detector"], t["eps_split"]) == k)
            print(f"  SKIPPING {n_skip} track set(s): {lp.name} is not "
                  f"COMPLETE (its stage-1 ledger is short of "
                  f"{len(frames)} frames)\n    finish it with: python "
                  f"pipelines/build_label_cube.py --detector {k[0]}")
        sets = [t for t in sets
                if (t["detector"], t["eps_split"]) not in missing]
        if not sets:
            raise SystemExit("no track set has a label cube; run stage 1 first")
        if not any(t["primary"] for t in sets):
            print("  NOTE: the PRIMARY track set is among those skipped")

    ledger = ledger_path()
    done = read_ledger(ledger, whash)
    todo = [t for t in sets if set_tag(t) not in done]
    print(f"  {len(done)} already built, {len(todo)} to do", flush=True)

    if todo:
        with runner.Runner(STAGE, total=len(todo), prefix=PREFIX) as run:
            for t in todo:
                if run.stopping:
                    break
                tag = set_tag(t)
                try:
                    nn, ne = run_one(t, frames, cubes, cats,
                                     float(trkr["merge_split_min_fraction"]),
                                     log=run.log)
                except Exception as exc:                        # noqa: BLE001
                    run.log(f"  {tag} FAILED: {exc}")
                    append_ledger(ledger, {"ok": False, "path": tag,
                                           "error": str(exc),
                                           "work_hash": whash})
                    run.progress(failed=1)
                    continue
                append_ledger(ledger, {"ok": True, "path": tag, **t,
                                       "n_nodes": nn, "n_edges": ne,
                                       "work_hash": whash})
                run.log(f"  {tag:46s} {nn:7d} nodes {ne:7d} edges"
                        f"{'   <- PRODUCT' if t['primary'] else ''}")
                run.progress(done=1)

    rows = pd.DataFrame(list(read_ledger(ledger, whash).values()))
    print(f"\n{len(rows)} track sets -> {shard_dir()}")
    if len(rows):
        print(f"  {int(rows.n_nodes.sum())} nodes, "
              f"{int(rows.n_edges.sum())} edges in all")

    write_manifest(track_dir() / "lineage.manifest.json", build_manifest(
        step="W5",
        inputs=sorted({str(label_cube_path(*k)) for k in cubes}
                      | {str(catalogue_path(*k)) for k in cats}),
        outputs=[shard_dir()],
        params={"track_section_hash": whash, "n_track_sets": int(len(rows)),
                "rule": trkr["rule"],
                "merge_split_min_fraction":
                    float(trkr["merge_split_min_fraction"]),
                "note": "The GRAPH is the product; tracks are views of it "
                        "under an identity policy, so the policy stays a "
                        "reported covariate rather than a hidden assumption "
                        "(hazard H3)."}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
