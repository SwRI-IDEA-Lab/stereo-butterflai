#!/usr/bin/env python
"""W5 stage 5: what the tracker's own events are locked to, and what identity buys.

TWO MEASUREMENTS, NEITHER OF THEM A GATE.

**1. W5's own hazard-H1 exposure, which nothing upstream has looked at.**
The detected footprint breathes with emission angle (defect D20), so the
overlap between consecutive frames -- and therefore the probability of a gap,
a split or a death -- depends on mu to the winning observer.  mu is locked to
three sub-observer longitudes that circulate in the Carrington frame at
exactly the Carrington rate, which is hazard H1's period.  If births and
deaths are observer-locked, then TRACK LIFETIME carries an m = 3 systematic,
in EVENT space, where the pre-registered gate never looked.

The same machinery scores it as the gate scored detections:
``gate.observer_frame_longitude`` -> ``gate.profile_by_rotation`` ->
``gate.gate_statistic``, now fed event counts.  **This decides nothing.**  The
pre-registered gate was stated on detection counts and its verdict is settled;
re-scoring a different quantity against ``gate_max_sigma`` and calling it a
verdict would be a second bite at a pre-registered criterion (conventions
section 9).  The sigma is printed beside the measurement because it is the
natural scale, and it is carried to W9 as a selection effect -- the way W4
carried the sigma-threshold's activity dependence.

**2. The near-side-blinded control: what the identity layer actually buys.**
Re-run the SAME tracker with every far-side detection blanked, and count how
many distinct identities a near-side-only view mints for what the full-Sun
tracker says is one region.  That is the degeneracy ButterflAI 2.0 called
structural -- Greenwich, Debrecen and KMAS all mint a new identifier for a
far-side survivor, so "recurrent nest" and "catalogue recurrence" were
indistinguishable before this dataset existed -- measured directly, on the
same objects, by the same code, with the only difference being what the
observer was allowed to see.

Blinding is a CLIP, not a re-detection: far-side cells are set to 0 in the
label map and the near-side remainder keeps its label.  So a blinded node is
the same node, and the correspondence needs no matching step at all.

Reported as a TRACKER CHARACTERISATION.  The Headline A claim is W10's, with
W9's null underneath it.

    python pipelines/measure_track_events.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai import grid                                         # noqa: E402
from stereo_butterflai.io import store, tables                             # noqa: E402
from stereo_butterflai.photometry import gate                              # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402
from stereo_butterflai.track import lineage, tracks as T                   # noqa: E402

from _w3_common import science_frames                                      # noqa: E402
from _w5_common import (blinded_path, cells_for_cube, event_profile_path,   # noqa: E402
                        events_path, label_cube_path,
                        nodes_path, primary_track_set, set_tag, track_dir,
                        tracker, tracks_path, work_hash_track)
from build_tracks import l0_per_position                                   # noqa: E402
from track_objects import shard_dir                                        # noqa: E402

N_BINS = 36       # 10 deg bins, as W3's gate and W4's upgrade both used


def event_rows(nodes: pd.DataFrame, edges: pd.DataFrame) -> dict:
    """``kind -> (lon, rotation)`` for every event the graph defines."""
    out = {"all_detections": (nodes["lon"].to_numpy(),
                              nodes["rotation"].to_numpy(),
                              nodes["pos"].to_numpy())}
    for name, sel in (("birth", nodes["is_birth"]),
                      ("death", nodes["is_death"]),
                      ("in_merge", nodes["in_merge"]),
                      ("in_split", nodes["in_split"])):
        g = nodes.loc[sel.to_numpy(dtype=bool)]
        out[name] = (g["lon"].to_numpy(), g["rotation"].to_numpy(),
                     g["pos"].to_numpy())
    if len(edges):
        g = edges.loc[edges["gap_frames"].to_numpy() > 0]
        if len(g):
            key = nodes.set_index(["pos", "label"])
            idx = list(zip(g["pos_to"].astype(int), g["label_to"].astype(int)))
            have = [i for i in idx if i in key.index]
            sub = key.loc[have]
            out["gap_closed"] = (sub["lon"].to_numpy(),
                                 sub["rotation"].to_numpy(),
                                 sub.index.get_level_values(0).to_numpy())
    return out


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--skip-blinded", action="store_true")
    a = ap.parse_args()

    trkr = tracker()
    whash = work_hash_track()
    ts = primary_track_set()
    frames = science_frames().reset_index(drop=True)[["frame_index", "t_obs"]]
    l0 = l0_per_position(frames)

    nodes = pd.read_parquet(shard_dir() / f"nodes_{set_tag(ts)}.parquet")
    edges = pd.read_parquet(shard_dir() / f"edges_{set_tag(ts)}.parquet")

    print("W5 stage 5: what the tracker's events are locked to")
    print(f"  work hash  {whash[:16]}")
    print(f"  track set  {set_tag(ts)}  (the product)")
    print(f"  {len(nodes)} detections, {len(edges)} edges, "
          f"{N_BINS} observer-frame bins")

    rows, prof_rows = [], []
    edges_deg = np.linspace(-180.0, 180.0, N_BINS + 1)
    centres = 0.5 * (edges_deg[:-1] + edges_deg[1:])
    for kind, (lon, rot, pos) in event_rows(nodes, edges).items():
        if lon.size < N_BINS:
            print(f"  {kind:16s} only {lon.size} events -- not profiled")
            continue
        rel = gate.observer_frame_longitude(lon, l0[pos.astype(int)])
        counts, rots = gate.profile_by_rotation(rel, rot, N_BINS)
        st = gate.gate_statistic(counts, mode=3)
        rows.append({"event": kind, "n_events": int(lon.size), **st,
                     "decides": False})
        # THE PROFILE ITSELF, not only its score.  A sigma with no curve
        # behind it cannot be looked at, and the figure that is supposed to
        # SHOW this measurement had nothing to draw: the stacked counts were
        # computed here, scored, and dropped on the floor.
        stack = counts.sum(axis=0)
        prof_rows.append(pd.DataFrame({
            "event": kind, "bin_centre": centres, "counts": stack,
            "n_rotations": int(rots.size),
            "counts_per_mean": stack / stack.mean() if stack.mean() else np.nan,
        }))

    ev = pd.DataFrame(rows)
    ev["set_tag"] = set_tag(ts)
    tables.write_table(ev, events_path())

    prof = pd.concat(prof_rows, ignore_index=True)
    prof["set_tag"] = set_tag(ts)
    prof["decides"] = False
    tables.write_table(prof, event_profile_path())
    print(f"  per-bin profiles -> {event_profile_path()}")

    print("\n  m = 3 in OBSERVER-FRAME longitude, per event kind.")
    print("  THIS DECIDES NOTHING -- the pre-registered gate was stated on")
    print("  detection counts and is settled; this is a selection effect for")
    print("  W9 to carry, reported in the same units so it is comparable.")
    print(f"    {'event':16s} {'n':>8s} {'frac_m3':>9s} {'sigma_P':>9s} "
          f"{'sigma_emp':>10s}")
    for r in ev.itertuples(index=False):
        print(f"    {r.event:16s} {r.n_events:8d} {r.frac_m:9.4f} "
              f"{r.sigma_poisson:9.3f} {r.sigma_empirical:10.3f}")

    # ------------------------------------------- the near-side-blinded run
    if not a.skip_blinded:
        print("\n  the near-side-blinded control: re-tracking with the far")
        print("  side blanked, exactly as a ground-based catalogue sees it")
        half = float(trkr["near_side_half_angle_deg"])
        cells = cells_for_cube(ts["detector"])
        ci = cells.index((ts["rung"], ts["min_area_deg2"]))
        ds = store.open_cube(label_cube_path(ts["detector"], ts["eps_split"]))
        arr = ds["labels"]
        lon_ax = grid.working_lon()

        def load_blinded(pos: int) -> np.ndarray:
            lab = arr.isel(time=pos, cell=ci).values
            near = np.abs(grid.lon_delta(lon_ax, l0[pos])) <= half
            return np.where(near[None, :], lab, 0).astype(lab.dtype)

        be, bn = lineage.build_lineage(
            load_blinded, frames, law=ts["rotation_law"],
            max_gap_frames=int(ts["max_gap_frames"]),
            min_fraction=float(trkr["merge_split_min_fraction"]))

        pol = str(trkr["identity_policy"])
        full = T.assign_tracks(nodes, edges, pol)
        blind = T.assign_tracks(bn, be, pol)
        j = full[["pos", "label", "track_id"]].merge(
            blind[["pos", "label", "track_id"]], on=["pos", "label"],
            how="inner", suffixes=("_full", "_blind"))
        minted = j.groupby("track_id_full")["track_id_blind"].nunique()

        ftr = T.summarise(full, edges, policy=pol, frames=frames, l0_deg=l0,
                          half_angle_deg=half)
        surv = ftr.set_index("track_id")["survived_transit"]
        trans = ftr.set_index("track_id")["n_far_side_transits"]
        m = pd.DataFrame({"n_blinded_ids": minted})
        m["survived_transit"] = surv.reindex(m.index).fillna(False)
        m["n_far_side_transits"] = trans.reindex(m.index).fillna(0)
        m["set_tag"] = set_tag(ts)
        tables.write_table(m.reset_index(),
                           blinded_path())

        s = m[m["survived_transit"]]
        print(f"    full-Sun tracks               {len(ftr)}")
        print(f"    blinded tracks                {blind['track_id'].nunique()}")
        print(f"    tracks completing a transit   {len(s)}")
        if len(s):
            print(f"    identities a near-side-only view mints for ONE such "
                  f"region:")
            print(f"      median {s.n_blinded_ids.median():.1f}, mean "
                  f"{s.n_blinded_ids.mean():.2f}, max {int(s.n_blinded_ids.max())}")
            print(f"      {100 * (s.n_blinded_ids >= 2).mean():.1f}% would be "
                  f"recorded as two or more separate regions")

    write_manifest(track_dir() / "events.manifest.json", build_manifest(
        step="W5",
        inputs=[nodes_path(), tracks_path()],
        outputs=[events_path()],
        params={"track_section_hash": whash, "n_bins": N_BINS,
                "set_tag": set_tag(ts), "decides": False,
                "note": "An observer-locked statistic on tracker EVENTS, "
                        "reported as a selection effect for W9.  It is NOT a "
                        "gate: the pre-registered gate was stated on "
                        "detection counts and its verdict is settled, and "
                        "re-scoring a different quantity against "
                        "gate_max_sigma would be a second bite at a "
                        "pre-registered criterion."}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
