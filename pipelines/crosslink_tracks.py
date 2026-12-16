#!/usr/bin/env python
"""W6 stage 2: join every KMAS group-day to an EUV TRACK.

W4 stopped at the frame -- "did the detector find this group" -- and that was
the right question for a recall benchmark.  W6 needs the next hop, because
every W6 judgement is made on a whole track rather than one frame (OUTLINE
section 7):

    group-day --nearest frame, +-12 h--> (frame, label)
              --the stored label map ---> a W5 lineage node
              --the node's own columns -> track_id_strict,
                                          track_id_dominant_parent

**Containment, tested against the label map.**  Not a bounding box -- a box is
not a footprint.  Not a radius, and never a nearest-object fallback: EUV plage
is systematically larger than its sunspot group, so the rule is "does the
group fall INSIDE the footprint" (OUTLINE section 6(a), conventions section 9).

**It selects nothing** (hard rule 8, decision D4).  Every output here is a
join table.  No catalogue row is removed, reweighted or reordered on the
strength of a KMAS match or its absence, and ``verify_w6.py`` counts the
catalogue before and after.

**The built-in cross-check.**  The recall this table implies at the primary
cell must reproduce W4's own benchmark, which was computed by a different code
path on a re-detected frame rather than on the stored label cube.  The stage
prints both and the difference; a disagreement means the label cube and the
catalogue have drifted apart, which is the one thing that would invalidate
every W5 and W6 number at once.

**Defect D29 is applied here, not described.**  Stage 1's no-group markers are
excluded from the denominator -- they are days with no observation written as
a zero row at the origin, not groups that went unrecovered -- and the stage
prints what the recall was with and without them.

Resumable per track set: a hard kill costs one set.

    python pipelines/crosslink_tracks.py --detach
    python pipelines/crosslink_tracks.py --status
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai import grid                                     # noqa: E402
from stereo_butterflai.config import load_config                        # noqa: E402
from stereo_butterflai.crosslink import link as L                       # noqa: E402
from stereo_butterflai.detect import qc                                 # noqa: E402
from stereo_butterflai.harvest import runner                            # noqa: E402
from stereo_butterflai.photometry import condition                      # noqa: E402
from stereo_butterflai.io import store, tables                          # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest # noqa: E402
from stereo_butterflai.runstate import append_ledger, read_ledger       # noqa: E402

from _w3_common import cube_path, geometry_cube_path, science_frames    # noqa: E402
from _w5_common import (cells_for_cube, label_cube_path, nodes_path,    # noqa: E402
                        set_tag)
from _w6_common import (catalog_dir, crosslink, crosslink_sets,         # noqa: E402
                        kmas_clean_path, links_path, mu_bins,
                        primary_crosslink_set, work_hash_crosslink,
                        xl_dir)
from build_tracks import l0_per_position                                # noqa: E402
from condition_cube import observer_wide, states_of                     # noqa: E402

STAGE = "crosslink"


def ledger_path() -> Path:
    return xl_dir() / ".crosslink_done.jsonl"


def shard_path(tag: str) -> Path:
    d = xl_dir() / "link_shards"
    d.mkdir(parents=True, exist_ok=True)
    return d / f"links_{tag}.parquet"


def geometry_path() -> Path:
    return xl_dir() / "group_geometry_w6.parquet"


def group_geometry(assigned: pd.DataFrame, sci: pd.DataFrame) -> pd.DataFrame:
    """mu and the winning observer AT EACH GROUP'S OWN POSITION.

    THE GROUP'S position, not the matched object's.  A group that was missed
    has no object, so taking mu from the object would leave every unrecovered
    row with no covariate -- and the completeness curve against emission
    angle, which is the whole reason the covariate is `mu_to_winner`, would be
    computed over the recovered rows alone and read 1.000 everywhere.  Found
    exactly that way on the first run.

    Identical to W4's benchmark path, including the three one-observer frames,
    whose stored geometry describes three observers and not the two that
    actually contributed: those are recomputed with `condition.frame_geometry`
    behind the same wedge mask (W2 section 5 -- the compositor's effective
    limb cutoff is not the same on all three).

    Computed ONCE for all 18 track sets and cached: the geometry a group was
    seen under does not depend on which threshold found it.
    """
    cfg = load_config()
    geom = store.open_cube(geometry_cube_path())
    raw = store.open_cube(cube_path())
    wide = observer_wide()
    by_frame = dict(list(assigned.groupby("frame_index")))
    one_obs = dict(zip(sci["frame_index"].astype(int),
                       sci.get("one_observer", pd.Series(False,
                                                         index=sci.index))))
    t_of = dict(zip(sci["frame_index"].astype(int), sci["t_obs"]))

    out = []
    for i, g in by_frame.items():
        i = int(i)
        if bool(one_obs.get(i, False)):
            frame = raw.euv304.isel(time=i).values
            row = wide[wide.t_obs == t_of[i]]
            st = states_of(row.iloc[0])
            mu, win, _ = condition.frame_geometry(
                st, frame, one_observer=True,
                rule=cfg.preregistered.winner_rule)
        else:
            mu = geom.mu.isel(time=i).values
            win = geom.winner.isel(time=i).values
        gi = grid.lat_index(g["lat"].to_numpy(dtype=float))
        gj = grid.lon_index(g["lon"].to_numpy(dtype=float))
        out.append(pd.DataFrame({
            "frame_index": i,
            "kmas_uid": g["kmas_uid"].to_numpy(),
            "t_obs": g["t_obs"].to_numpy(),
            "mu_to_winner": np.asarray(mu)[gi, gj].astype(float),
            "winner": np.asarray(win)[gi, gj].astype(int)}))
    return pd.concat(out, ignore_index=True)


def link_one_set(ts: dict, kmas: pd.DataFrame, nodes: pd.DataFrame,
                 l0: np.ndarray, half: float) -> pd.DataFrame:
    """The cross-link for one track set, frame by frame.

    ``nodes`` is this set's slice of the PUBLISHED lineage node table, not of
    ``track_objects.py``'s shards.  The shards are written before identity is
    assigned and carry no ``track_id_*`` at all; reading them here produced a
    cross-link with no tracks in it, which is the one thing W6 exists to add.
    The published table is also the product of record, which is what a
    downstream join should be keyed to.
    """
    tag = set_tag(ts)
    cells = cells_for_cube(ts["detector"])
    ci = cells.index((ts["rung"], ts["min_area_deg2"]))
    ds = store.open_cube(label_cube_path(ts["detector"], ts["eps_split"]))
    arr = ds["labels"]

    out = []
    for pos, sub in kmas.groupby("pos"):
        labels = arr.isel(time=int(pos), cell=ci).values
        out.append(L.link_frame_labels(labels, sub))
    links = pd.concat(out, ignore_index=True) if out else kmas.iloc[:0].copy()

    links = L.attach_tracks(links, nodes)

    links["set_tag"] = tag
    links["detector"] = ts["detector"]
    links["rung"] = float(ts["rung"])
    links["min_area_deg2"] = float(ts["min_area_deg2"])
    # Named so a reader cannot mistake it for an identity policy: the LINK is
    # policy-free, and both policies' track ids ride on the same row.
    links["policy_free"] = True

    # Geometry: OUR OWN, never KMAS's dist_center (hard rule 11).  The
    # object's own mu rides along under its own name; `mu_to_winner` is the
    # GROUP's, merged in by the caller from `group_geometry`, because an
    # unrecovered group has no object to take one from.
    links["object_mu_centroid"] = links.get("mu_centroid", np.nan)
    l0_row = l0[links["pos"].to_numpy(dtype=int)]
    links["lon_minus_l0"] = grid.lon_delta(links["lon"].to_numpy(dtype=float),
                                           l0_row)
    links["near_side"] = np.abs(links["lon_minus_l0"].to_numpy()) <= half
    return links


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--status", action="store_true")
    a = ap.parse_args()

    if a.status:
        return runner.print_status(STAGE)
    if a.detach and not runner.is_detached_child():
        runner.detach(STAGE, prefix="w6",
                      status_cmd="python pipelines/crosslink_tracks.py --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    xl = crosslink()
    whash = work_hash_crosslink()
    half = float(xl["near_side_half_angle_deg"])
    window = float(xl["match_window_h"])

    frames = science_frames().reset_index(drop=True)[["frame_index", "t_obs"]]
    l0 = l0_per_position(frames)

    kmas_all = pd.read_parquet(kmas_clean_path())
    markers = int(kmas_all["is_no_group_marker"].sum())
    kmas = kmas_all.loc[~kmas_all["is_no_group_marker"]].reset_index(drop=True)

    print("W6 stage 2: KMAS group-days -> EUV tracks, by footprint containment")
    print(f"  work hash  {whash[:16]}")
    print(f"  rule       {xl['match_rule']}, nearest frame within "
          f"+-{window:g} h")
    print(f"  near side  |lon - L0| <= {half:g} deg, from grid.L0 (hard rule 11)")
    print(f"  {len(kmas)} group-days, after removing {markers} D29 no-group "
          f"markers")

    assigned = L.assign_to_frames(kmas, frames, window_h=window)
    outside = int(assigned.attrs.get("unbenchmarkable_group_days", 0))
    print(f"  {len(assigned)} assigned to a frame; {outside} fell outside "
          f"every window (coverage, not a detection failure)")

    gpath = geometry_path()
    if gpath.exists():
        geo = pd.read_parquet(gpath)
        print(f"  geometry per group-day: reusing {gpath.name}")
    else:
        print("  geometry per group-day: mu and the winning observer at each "
              "GROUP's own position")
        geo = group_geometry(assigned, science_frames().reset_index(drop=True))
        tables.write_table(geo, gpath)
    assigned = assigned.merge(geo[["frame_index", "kmas_uid", "t_obs",
                                   "mu_to_winner", "winner"]],
                              on=["frame_index", "kmas_uid", "t_obs"],
                              how="left")
    miss = int(assigned["mu_to_winner"].isna().sum())
    if miss:
        print(f"    WARNING: {miss} group-days have no geometry")

    nodes_all = pd.read_parquet(nodes_path())
    print(f"  {len(nodes_all)} lineage nodes over "
          f"{nodes_all['set_tag'].nunique()} sets, carrying both policies' "
          f"track ids")

    sets = crosslink_sets()
    ledger = ledger_path()
    done = read_ledger(ledger, whash)
    todo = [ts for ts in sets if set_tag(ts) not in done]
    print(f"  {len(sets)} track sets, {len(done)} already linked, "
          f"{len(todo)} to do", flush=True)

    if todo:
        with runner.Runner(STAGE, total=len(todo), prefix="w6") as run:
            for ts in todo:
                if run.stopping:
                    break
                tag = set_tag(ts)
                try:
                    links = link_one_set(
                        ts, assigned,
                        nodes_all.loc[nodes_all["set_tag"] == tag],
                        l0, half)
                    links.to_parquet(shard_path(tag), index=False)
                except Exception as exc:                       # noqa: BLE001
                    run.log(f"  {tag} FAILED: {exc}")
                    append_ledger(ledger, {"ok": False, "path": tag,
                                           "error": str(exc),
                                           "work_hash": whash})
                    run.progress(failed=1)
                    continue
                rec = int(links["recovered"].sum())
                append_ledger(ledger, {
                    "ok": True, "path": tag, "set_tag": tag,
                    "n_rows": int(len(links)), "n_recovered": rec,
                    "role": ts["role"], "work_hash": whash})
                run.progress(done=1)
                run.log(f"  {tag:42s} {len(links):6d} rows, {rec:6d} recovered")

    tags = [set_tag(ts) for ts in sets if shard_path(set_tag(ts)).exists()]
    if not tags:
        print("\nno shards written")
        return 1
    all_links = pd.concat([pd.read_parquet(shard_path(t)) for t in tags],
                          ignore_index=True)
    keep = [c for c in L.LINK_COLUMNS if c in all_links.columns]
    tables.write_table(all_links[keep], links_path())
    print(f"\n  {len(all_links)} rows across {len(tags)} track sets -> "
          f"{links_path()}")

    # ------------------------------------------- the built-in cross-check
    prim = primary_crosslink_set()
    p = all_links.loc[all_links["set_tag"] == set_tag(prim)]
    our = float(p["recovered"].mean()) if len(p) else float("nan")
    print("\n  CROSS-CHECK against W4's own benchmark, which re-detected each")
    print("  frame rather than reading the stored label cube:")
    print(f"    W6 recall at the primary cell          {our:.4f}  "
          f"(n = {len(p)})")
    w4 = catalog_dir() / "kmas_benchmark_parity.parquet"
    if w4.exists():
        b = pd.read_parquet(w4)
        s = b[(b["rung"] == prim["rung"])
              & (b["min_area_deg2"] == prim["min_area_deg2"])]
        pub = float(s["recovered"].mean())
        phantom = (s["lat"] == 0.0) & (s["lon"] == 0.0)
        clean = float(s.loc[~phantom, "recovered"].mean())
        print(f"    W4 as published                        {pub:.4f}  "
              f"(n = {len(s)})")
        print(f"    W4 with the {int(phantom.sum())} D29 markers removed      "
              f"   {clean:.4f}  (n = {int((~phantom).sum())})")
        print(f"    W6 - W4(clean)                         {our - clean:+.4f}")
        print("    The published 0.9265 was DEPRESSED by D29: a no-group day")
        print("    sits at Carrington longitude 0, is almost never inside an")
        print("    object, and counted as a miss.  KMAS selects nothing, so")
        print("    this corrects an ESTIMATOR and moves no operating point")
        print("    (conventions section 10.6).")

    # ------------------------------------------- the completeness curve
    curve = L.recall_by(p, by="mu_to_winner", bins=mu_bins())
    print("\n  recall against emission angle to the WINNING observer")
    print("  (never against distance from the sub-Earth point, and never")
    print("   against longitude: the near side rotates at exactly the")
    print("   Carrington rate, which is hazard H1's period)")
    for r in curve.itertuples(index=False):
        if r.n:
            print(f"    mu {str(r.bin):>14s}  n={int(r.n):5d}  "
                  f"recall {r.recall:.4f} +- {r.recall_err:.4f}")

    # Blending, the W5 section 9 number re-measured in link space.
    blended = p.loc[p["recovered"] & (p["groups_in_object"] >= 2)]
    nrec = int(p["recovered"].sum())
    print(f"\n  {len(blended)} of {nrec} recovered group-days "
          f"({100 * len(blended) / max(nrec, 1):.2f}%) sit in an object "
          f"holding >= 2 groups")

    write_manifest(xl_dir() / "kmas_links_w6.manifest.json", build_manifest(
        step="W6", inputs=[kmas_clean_path()], outputs=[links_path()],
        params={"crosslink_section_hash": whash,
                "n_rows": int(len(all_links)), "n_track_sets": len(tags),
                "primary_set_tag": set_tag(prim),
                "primary_recall": our,
                "n_group_days": int(len(kmas)),
                "n_d29_markers_excluded": markers,
                "n_outside_window": outside,
                "match_rule": xl["match_rule"],
                "note": "Footprint containment against the stored label map, "
                        "joined through the W5 node table to both identity "
                        "policies' track ids.  It SELECTS NOTHING (hard rule "
                        "8): every output is a join, no catalogue row is "
                        "removed.  D29 markers are excluded from the "
                        "denominator -- they are days with no observation, "
                        "not groups that went unrecovered."}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
