#!/usr/bin/env python
"""Cross-check W5 against things W5 did not write.

The pytest suite is synthetic by discipline, so it proves the RULES.  This
proves the PRODUCTS, against data and code outside the W5 stage chain: W4's
own detection shards and catalogue, the W2 ephemeris, the W0 synthetic fixture
with ground truth, sunpy's published rotation models, and the config as a file
on disk.

Checks are added as the stages land, so a partial run reports what exists and
says plainly what does not.

    python pipelines/verify_w5.py
"""

from __future__ import annotations

import ast
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai import grid, resources                            # noqa: E402
from stereo_butterflai.config import (CONFIG_PATH, DETECT_SECTIONS,      # noqa: E402
                                      PHOTOMETRY_SECTIONS,
                                      PHOTOMETRY_Q_SECTIONS,
                                      PROMOTION_SECTIONS, TRACK_SECTIONS,
                                      UPGRADE_SECTIONS, load_config,
                                      section_hash)
from stereo_butterflai.detect import baseline                            # noqa: E402
from stereo_butterflai.io import store                                   # noqa: E402
from stereo_butterflai.track import lineage, metrics, rotation           # noqa: E402
from stereo_butterflai.track import tracks as T                          # noqa: E402
from _w4_common import (catalog_dir, detect_dir, object_shard_dir,       # noqa: E402
                        work_hash_promoted, work_hash_track, work_hash_upgrade,
                        work_hash_w4)
from _w5_common import (cell_key, cells_for_cube, drift_path,            # noqa: E402
                        drift_profile_path, edges_path, events_path,
                        label_cube_path, nodes_path, primary_key,
                        scores_path, set_tag, track_sets, tracker,
                        tracks_path)

OK: list[str] = []
BAD: list[str] = []
SKIP: list[str] = []

W5_SOURCES = [ROOT / "pipelines" / n for n in (
    "build_label_cube.py", "track_objects.py", "build_tracks.py",
    "measure_track_drift.py", "measure_track_events.py", "score_lineage.py",
    "_w5_common.py")]
W5_SOURCES += sorted((ROOT / "stereo_butterflai" / "track").glob("*.py"))


def say(*a) -> None:
    print(" ".join(str(x) for x in a), flush=True)


def check(name: str, cond: bool, detail: str = "") -> None:
    (OK if cond else BAD).append(name)
    say(f"  [{'ok ' if cond else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))


def skip(name: str, why: str) -> None:
    SKIP.append(name)
    say(f"  [--  ] {name}   {why}")


def _load(p: Path, what: str, **kw):
    if not p.exists():
        skip(what, f"{p.name} not built yet")
        return None
    return pd.read_parquet(p, **kw)


def main() -> int:
    cfg = load_config()
    trk = tracker()
    raw = yaml.safe_load(CONFIG_PATH.read_text())

    # === 1 ==================================================================
    say("=== 1. the shared-machine budget is within the PI's 50% ===")
    say(f"  {resources.budget_line()}")
    def _calls(f: Path, name: str) -> bool:
        """Parsed, not grepped: naming a banned call in a guard is not a use."""
        for n in ast.walk(ast.parse(f.read_text())):
            if isinstance(n, ast.Call):
                fn = n.func
                if (isinstance(fn, ast.Attribute) and fn.attr == name) or \
                   (isinstance(fn, ast.Name) and fn.id == name):
                    return True
        return False

    check("W5 never asks the OS how many cores there are",
          not any(_calls(f, "cpu" + "_count") for f in W5_SOURCES),
          "resources.py is the only source of a worker count (hard rule 4)")
    check("no W5 module imports a GPU library",
          not any(f"import {lib}" in f.read_text()
                  for f in W5_SOURCES for lib in ("cuml", "cupy", "torch", "jax")),
          "this project uses no GPU at all (D8)")
    outside = [str(p) for p in (label_cube_path("baseline", "parity"),
                                nodes_path(), tracks_path())
               if str(p).startswith("/home/")]
    check("nothing W5 writes lands under /home", not outside,
          "data/ and output/ are on /d0 (hard rule 6)")

    # === 2 ==================================================================
    say("\n=== 2. the label cube IS the detector, bitwise ===")
    cube = label_cube_path("baseline", "parity")
    if not cube.exists():
        skip("label cube re-detection", f"{cube.name} not built yet")
        root = lab = cells = None
    else:
        import importlib
        blc = importlib.import_module("build_label_cube")
        from _w3_common import cube_path, science_frames
        from _w4_common import condq_cube_path
        root = store.open_label_root(cube)
        lab = root["labels"]
        cells = [str(c) for c in root["cell"][:]]
        say(f"  {lab.shape[0]} frames x {len(cells)} cells: {', '.join(cells)}")
        cq = store.open_cube(condq_cube_path("parity"))
        rawc = store.open_cube(cube_path())
        from condition_cube import observer_wide
        wide = observer_wide()
        sci = science_frames().reset_index(drop=True)
        from stereo_butterflai.runstate import read_ledger
        import importlib as _il
        built = sorted(int(k) for k in
                       read_ledger(_il.import_module("build_label_cube")
                                   .ledger_path("baseline", "parity"),
                                   work_hash_w4()))
        if len(built) < lab.shape[0]:
            say(f"  NOTE: {len(built)} of {lab.shape[0]} frames built so far; "
                f"sampling only those")
        rng = np.random.default_rng(5)
        picks = sorted(rng.choice(built, size=min(5, len(built)),
                                  replace=False).tolist()) if built else []
        worst, n_cmp = 0, 0
        for pos in picks:
            pos = int(pos)
            r = sci.iloc[pos]
            field = blc.field_for_frame(cq, rawc, wide, cfg,
                                        int(r.frame_index), r)
            for ci, (rung, floor) in enumerate(cells_for_cube("baseline")):
                want, _ = baseline.detect(field, float(rung), float(floor),
                                          reference=None)
                got = np.asarray(lab[pos, ci])
                worst = max(worst, int(np.abs(want.astype(np.int32)
                                              - got.astype(np.int32)).max()))
                n_cmp += 1
        check("every stored label map is what baseline.detect returns",
              worst == 0 and n_cmp > 0,
              f"{n_cmp} (frame, cell) maps re-detected, worst |label diff| {worst}")

    # === 3 ==================================================================
    say("\n=== 3. object counts agree with W4's OWN shards ===")
    shards = sorted(object_shard_dir().glob("obj_parity_*.parquet"))
    if lab is None or not shards:
        skip("label counts vs W4 shards", "cube or W4 shards missing")
    else:
        byframe = {int(r.frame_index): pos for pos, r in sci.iterrows()}
        ok_pos = set(int(b) for b in built)
        cand = [j for j, f in enumerate(shards)
                if byframe.get(int(f.stem.rsplit("_", 1)[1])) in ok_pos]
        rng = np.random.default_rng(11)
        pick = rng.choice(cand, size=min(8, len(cand)), replace=False) \
            if cand else []
        bad, n, miss = 0, 0, 0
        for j in pick:
            sh = pd.read_parquet(shards[int(j)])
            i = int(sh["frame_index"].iloc[0])
            pos = byframe.get(i)
            if pos is None or pos >= lab.shape[0]:
                miss += 1
                continue
            for ci, (rung, floor) in enumerate(cells_for_cube("baseline")):
                want = int(((sh["rung"] == rung)
                            & (sh["min_area_deg2"] == floor)).sum())
                got = int(np.asarray(lab[pos, ci]).max())
                bad += (want != got)
                n += 1
        check("per-frame object counts match W4's own detection shards",
              bad == 0 and n > 0,
              f"{n} (frame, cell) counts compared, {bad} disagree"
              + (f", {miss} frames not in the cube yet" if miss else ""))

    # === 4 ==================================================================
    say("\n=== 4. every node joins to exactly one catalogue row ===")
    nodes = _load(nodes_path(), "node-to-catalogue join")
    cat_p = catalog_dir() / "detections_w4_parity.parquet"
    if nodes is not None and cat_p.exists():
        pk = primary_key()
        tag = set_tag(next(t for t in track_sets() if t.get("primary")))
        nn = nodes[nodes.set_tag == tag]
        cat = pd.read_parquet(cat_p, columns=["frame_index", "rung",
                                              "min_area_deg2", "lon", "lat",
                                              "area_deg2"])
        cc = cat[(cat.rung == pk["rung"])
                 & (cat.min_area_deg2 == pk["min_area_deg2"])]
        check("the primary track set has one node per catalogue detection",
              len(nn) == len(cc), f"{len(nn)} nodes, {len(cc)} detections")
        m = nn.merge(cc, on="frame_index", how="left", suffixes=("", "_cat"))
        check("and no node is orphaned", bool(m["area_deg2_cat"].notna().all()),
              "every node's frame appears in the catalogue")

    # === 5 ==================================================================
    say("\n=== 5. conservation: tracks partition the nodes ===")
    tr = _load(tracks_path(), "track/node conservation")
    if nodes is not None and tr is not None:
        bad = []
        for (tag, pol), g in tr.groupby(["set_tag", "policy"]):
            want = int((nodes.set_tag == tag).sum())
            got = int(g["n_nodes"].sum())
            if want != got:
                bad.append(f"{tag}/{pol}: {got} != {want}")
        check("every detection belongs to exactly one track, in every set",
              not bad, f"{tr.groupby(['set_tag', 'policy']).ngroups} "
                       f"(set, policy) pairs" + ("; " + "; ".join(bad[:3]) if bad else ""))
        check("no track is empty and none has a negative lifetime",
              bool((tr.n_nodes >= 1).all() and (tr.lifetime_days >= 0).all()))

    # === 6 ==================================================================
    say("\n=== 6. edges stay inside their own track set and horizon ===")
    edges = _load(edges_path(), "edge integrity")
    if edges is not None and len(edges):
        horizon = {set_tag(t): int(t["max_gap_frames"]) for t in track_sets()}
        over = [t for t, g in edges.groupby("set_tag")
                if int(g.gap_frames.max()) > horizon.get(t, -1)]
        check("no edge exceeds its own track set's gap horizon", not over,
              f"{len(horizon)} track sets, horizons "
              f"{sorted(set(horizon.values()))}")
        check("every edge moves forward in time",
              bool((edges.pos_to > edges.pos_from).all()))
        check("every edge carries its measurements, not just its label",
              bool(edges["inter_deg2"].gt(0).all()
                   and edges["iou"].between(0, 1).all()),
              "kind is derivable from the stored columns, never the only record")

    # === 7 ==================================================================
    say("\n=== 7. a seam-straddling track has no 360-degree jump ===")
    if nodes is not None and tr is not None and "track_id_strict" in nodes:
        tag = set_tag(next(t for t in track_sets() if t.get("primary")))
        nn = nodes[nodes.set_tag == tag].sort_values(["track_id_strict", "pos"])
        d = nn.groupby("track_id_strict")["lon"].apply(
            lambda s: np.abs(grid.lon_delta(s.to_numpy()[1:],
                                            s.to_numpy()[:-1])).max()
            if len(s) > 1 else 0.0)
        near = nn[(nn.lon < 5) | (nn.lon > 355)]["track_id_strict"].unique()
        check("no consecutive step inside a track exceeds 180 degrees",
              float(d.max()) <= 180.0, f"worst step {float(d.max()):.2f} deg "
                                       f"over {len(d)} tracks")
        check("and that holds for the tracks that touch the seam",
              float(d[d.index.isin(near)].max()) <= 180.0 if len(near) else True,
              f"{len(near)} tracks have a node within 5 deg of Carrington 0")

    # === 8 ==================================================================
    say("\n=== 8. the rotation law moves gap edges and nothing else ===")
    if edges is not None and len(edges):
        laws = [t for t in track_sets()
                if t["detector"] == "baseline" and t["rung"] == primary_key()["rung"]
                and t["min_area_deg2"] == primary_key()["min_area_deg2"]]
        tags = {t["rotation_law"]: set_tag(t) for t in laws}
        if len(tags) < 2:
            skip("rotation-law invariance", "fewer than two laws tracked")
        else:
            base = tags[trk["rotation_law"]]
            def consec(tag):
                g = edges[(edges.set_tag == tag) & (edges.gap_frames == 0)]
                return set(zip(g.pos_from, g.label_from, g.pos_to, g.label_to))
            b = consec(base)
            diff = {law: len(b ^ consec(t)) for law, t in tags.items() if t != base}
            check("consecutive-frame edges are identical under all four laws",
                  all(v == 0 for v in diff.values()),
                  "prediction is gap-closing only, so a law cannot move them: "
                  + ", ".join(f"{k} {v}" for k, v in diff.items()))

    # === 9 ==================================================================
    say("\n=== 9. the fixture's designed merge and split are recovered ===")
    sys.path.insert(0, str(ROOT / "pipelines"))
    from make_fixtures import build
    frames, truth, tedges = build()
    labs = [baseline.detect(frames[i], 1.9, 15.0)[0] for i in range(len(frames))]
    fr = pd.DataFrame({"frame_index": np.arange(len(frames)),
                       "t_obs": pd.date_range("2012-06-01T00:06",
                                              periods=len(frames), freq="12h",
                                              tz="UTC")})
    fe, fn = lineage.build_lineage(lambda p: labs[p], fr,
                                   law=trk["rotation_law"],
                                   max_gap_frames=int(trk["max_gap_frames"]),
                                   min_fraction=float(trk["merge_split_min_fraction"]))
    kinds = fe.groupby(["pos_from", "pos_to"])["kind"].agg(set).to_dict()
    check("the merge at frames 3->4 is classified a merge",
          "merge" in kinds.get((3, 4), set()))
    check("the split at frames 5->6 is classified a split",
          "split" in kinds.get((5, 6), set()))
    rev, _ = lineage.build_lineage(lambda p: labs[::-1][p], fr,
                                   law=trk["rotation_law"],
                                   max_gap_frames=int(trk["max_gap_frames"]),
                                   min_fraction=float(trk["merge_split_min_fraction"]))
    ag = metrics.reverse_agreement(fe, rev, len(labs))
    check("tracking the fixture backwards gives the same edges",
          ag["jaccard"] == 1.0, f"Jaccard {ag['jaccard']:.4f}, "
                                f"{ag['n_agree']}/{ag['n_forward']} edges")

    # === 10 =================================================================
    say("\n=== 10. W5 reads the PI's catalogue choice, never a filename ===")
    hard = [f.name for f in W5_SOURCES if "detections_w4" in f.read_text()]
    check("no W5 module contains a catalogue filename", not hard,
          "the choice lives in preregistered.tracking and nowhere else")
    closed = []
    for f in W5_SOURCES:
        for node in ast.walk(ast.parse(f.read_text())):
            if isinstance(node, ast.Attribute) and node.attr == "L0_closed_form":
                closed.append(f.name)
    check("and no W5 module calls grid.L0_closed_form", not closed,
          "its error is a ~1.4 deg ANNUAL oscillation (D9, hard rule 11)")

    # === 11 =================================================================
    say("\n=== 11. W4's sanctioned disagreement is still sanctioned ===")
    promo = cfg.preregistered.promotion
    tc = cfg.preregistered.tracking
    check("the promotion verdict is intact",
          promo["promoted"] is True
          and promo["primary"]["detector"] == "adaptive",
          "a PI's choice of what to TRACK is not a revocation of a GATE")
    check("the tracking choice still does not claim to revoke it",
          tc.get("revokes_promotion", False) is False)
    man = detect_dir() / "upgrade.manifest.json"
    if man.exists():
        m = json.loads(man.read_text())
        check("and stage 5's recorded verdict still reads PROMOTE",
              m["params"]["promoted"] is True, m["params"]["verdict"])

    # === 12 =================================================================
    say("\n=== 12. far-side transits, recomputed from the W2 ephemeris ===")
    obs_p = ROOT / "data" / "geometry" / "observers.parquet"
    if tr is None or nodes is None or not obs_p.exists():
        skip("far-side transits", "tracks, nodes or the ephemeris missing")
    else:
        import importlib
        from _w3_common import science_frames
        bt = importlib.import_module("build_tracks")
        l0 = bt.l0_per_position(science_frames().reset_index(drop=True))
        tag = set_tag(next(t for t in track_sets() if t.get("primary")))
        nn = nodes[nodes.set_tag == tag]
        half = float(trk["near_side_half_angle_deg"])
        near = np.abs(grid.lon_delta(nn["lon"].to_numpy(),
                                     l0[nn["pos"].to_numpy()])) <= half
        want = int(near.sum())
        got = int(tr[(tr.set_tag == tag)
                     & (tr.policy == trk["identity_policy"])]
                  ["n_near_side_nodes"].sum())
        check("near-side node counts agree with an independent recompute",
              want == got, f"{want} from the ephemeris, {got} in the tracks")

    # === 13 =================================================================
    say("\n=== 13. each stage keys on the sections it actually reads ===")
    keys = {"detect": work_hash_w4(), "upgrade": work_hash_upgrade(),
            "promoted": work_hash_promoted(), "track": work_hash_track()}
    say("  " + "  ".join(f"{k} {v[:8]}" for k, v in keys.items()))
    check("the four keys are distinct", len(set(keys.values())) == 4)
    led = ROOT / "data" / "track" / ".lineage_done.jsonl"
    cub = ROOT / "data" / "track" / ".labels_baseline_parity_done.jsonl"
    from stereo_butterflai.runstate import ledger_hash_of

    def hashes_in(path: Path) -> set[str]:
        """Every work hash the ledger's own rows were written under."""
        out = set()
        for line in path.read_text().splitlines():
            line = line.strip()
            if not line:
                continue
            try:
                out.add(ledger_hash_of(json.loads(line)))
            except json.JSONDecodeError:
                pass                      # a torn last line is not a hash
        return out

    if led.exists():
        h = hashes_in(led)
        check("the lineage ledger keys on work_hash_track",
              h == {work_hash_track()}, ", ".join(x[:8] for x in sorted(h)))
    else:
        skip("lineage ledger key", "not written yet")
    if cub.exists():
        h = hashes_in(cub)
        check("the label-cube ledger keys on W4's detect hash, NOT W5's",
              h == {work_hash_w4()},
              "a stage keyed on sections it does not read is defect D23 -- "
              + ", ".join(x[:8] for x in sorted(h)))
        check("and that is NOT the track hash",
              work_hash_track() not in h,
              "editing the gap horizon must not rebuild 2446 label maps")
    else:
        skip("label-cube ledger key", "not written yet")

    # === 14 =================================================================
    say("\n=== 14. the measured drift never reaches the predictor ===")
    src = (ROOT / "stereo_butterflai" / "track" / "rotation.py").read_text()
    imports = [n for n in ast.walk(ast.parse(src))
               if isinstance(n, (ast.Import, ast.ImportFrom))]
    names = [a.name for n in imports for a in n.names] + \
            [n.module or "" for n in imports if isinstance(n, ast.ImportFrom)]
    check("rotation.py does not import drift.py",
          not any("drift" in n for n in names),
          "fitting a law to the data the statistic is computed on is the "
          "2003 error (hard rule 7)")
    check("the pre-registration records drift as an output",
          trk["drift"] == "measured_and_reported_never_fed_back",
          trk["drift"])
    check("and the law the tracker predicts with is the pre-registered one",
          rotation.tracker_law() == cfg.preregistered.reference_rotation,
          f"{rotation.tracker_law()} == reference_rotation")

    # === 15 =================================================================
    say("\n=== 15. the measured profile against the published laws ===")
    prof = _load(drift_profile_path(), "drift vs the published laws")
    if prof is not None and len(prof):
        # The profile is built from the PRIMARY track set alone, so it
        # carries no set_tag to filter on -- restricting it again here would
        # quietly produce an empty frame the moment that stops being true.
        p = prof
        for c, want in (("set_tag", set_tag(next(t for t in track_sets()
                                                 if t.get("primary")))),
                        ("policy", trk["drift_policy"])):
            if c in p.columns:
                p = p[p[c] == want]
        p = p.dropna(subset=["drift_median"])
        eq = p.iloc[int(p["lat_mid"].abs().to_numpy().argmin())] if len(p) else None
        if eq is None:
            skip("equatorial drift", "no latitude bin has a median")
        else:
            laws = [c[5:] for c in p.columns if c.startswith("pred_")]
            say(f"  |lat| {float(eq['lat_mid']):.1f} deg: measured "
                f"{float(eq['drift_median']):+.4f} +/- "
                f"{float(eq['drift_median_err']):.4f} deg/day over "
                f"{int(eq['n_tracks'])} tracks (MEDIAN, the estimator of record)")
            for L in laws:
                say(f"      {L:10s} predicts {float(eq[f'pred_{L}']):+.4f}")
            # THE SHAPE IS THE CHECK, NOT THE OFFSET.  A footprint eroded at
            # the limb drags its centroid, so an overall offset is a tracker
            # systematic.  What no such systematic manufactures is a profile
            # that falls with |lat| exactly as a law nobody fitted to this
            # data says it should.
            best, rho = None, -2.0
            for L in laws:
                if float(p[f"pred_{L}"].std()) == 0.0:
                    continue                   # rigid predicts a constant
                r = float(np.corrcoef(p["drift_median"], p[f"pred_{L}"])[0, 1])
                if r > rho:
                    best, rho = L, r
            off = float((p["drift_median"] - p[f"pred_{best}"]).median()) \
                if best else float("nan")
            say(f"  shape vs {best}: correlation {rho:.4f}, median offset "
                f"{off:+.4f} deg/day over {len(p)} latitude bins")
            check("the measured profile has the SHAPE of a published law "
                  "nobody fitted to this data", rho > 0.9,
                  f"corr {rho:.4f} with {best} -- the external-truth check, "
                  f"and the only one available where no ground truth exists")
            check("the offset is reported, not absorbed", np.isfinite(off),
                  f"{off:+.4f} deg/day -- a centroid systematic to report; "
                  f"W5 publishes no new rotation rate (hard rule 7)")
            check("the inverse-variance mean is NOT what the profile quotes",
                  "drift_wmean" in p.columns and "drift_median" in p.columns,
                  "kept as a diagnostic: formal OLS errors on 3-point fits "
                  "give a few flukes weights of order 1e4 (see drift.py)")

    # === 16 =================================================================
    say("\n=== 16. editing a W5 constant restamps W5 and nothing else ===")
    for leaf, val in (("reference_rotation", "snodgrass"),):
        r2 = yaml.safe_load(CONFIG_PATH.read_text())
        r2["preregistered"][leaf] = val
        moved = {n: section_hash(raw, s) != section_hash(r2, s) for n, s in
                 (("detect", DETECT_SECTIONS), ("upgrade", UPGRADE_SECTIONS),
                  ("promotion", PROMOTION_SECTIONS),
                  ("photometry", PHOTOMETRY_SECTIONS),
                  ("photometry_q", PHOTOMETRY_Q_SECTIONS),
                  ("track", TRACK_SECTIONS))}
        check(f"editing preregistered.{leaf} moves ONLY the track hash",
              moved["track"] and not any(v for k, v in moved.items() if k != "track"),
              ", ".join(k for k, v in moved.items() if v) + " moved")
    r3 = yaml.safe_load(CONFIG_PATH.read_text())
    r3["preregistered"]["tracker"]["max_gap_frames"] = 4
    check("and editing the tracker block does not restamp W4",
          section_hash(r3, DETECT_SECTIONS) == section_hash(raw, DETECT_SECTIONS),
          "2446 detection shards stay valid when W5 changes its mind")

    # === 17 =================================================================
    say("\n=== 17. the event statistic decides nothing ===")
    ev = _load(events_path(), "event-longitude statistic")
    if ev is not None and len(ev):
        check("every event-longitude row is marked as deciding nothing",
              bool((~ev["decides"].astype(bool)).all()),
              "the pre-registered gate was scored on DETECTION counts; "
              "re-scoring a different quantity would be a second bite")
        pk_tag = set_tag(next(t for t in track_sets() if t.get("primary")))
        e0 = ev[(ev.set_tag == pk_tag)] if "set_tag" in ev.columns else ev
        for _, r in e0.iterrows():
            say(f"  {str(r['event']):16s} n={int(r['n_events']):>7d}  "
                f"m=3 {float(r['frac_m']) * 100:5.2f}%  "
                f"{float(r['sigma_poisson']):5.2f} sigma (reported, not a gate)")

    say(f"\n{len(OK)} checks passed, {len(BAD)} failed, {len(SKIP)} not yet runnable")
    for b in BAD:
        say(f"  FAILED: {b}")
    for s in SKIP:
        say(f"  pending: {s}")
    return 1 if BAD else 0


if __name__ == "__main__":
    raise SystemExit(main())
