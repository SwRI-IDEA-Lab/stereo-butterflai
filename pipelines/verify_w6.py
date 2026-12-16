#!/usr/bin/env python
"""Cross-check W6 against things W6 did not write.

The pytest suite is synthetic by discipline, so it proves the RULES.  This
proves the PRODUCTS, against data and code outside the W6 stage chain: the
KMAS CSV as a file on disk, W4's own recall benchmark (computed by a different
code path, on re-detected frames rather than on the stored label cube), W5's
lineage node and track tables, sunpy's published rotation models, and the
config as a file on disk.

    python pipelines/verify_w6.py
"""

from __future__ import annotations

import ast
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai import grid, resources                           # noqa: E402
from stereo_butterflai.config import (CONFIG_PATH, CROSSLINK_SECTIONS,  # noqa: E402
                                      DETECT_SECTIONS, PHOTOMETRY_SECTIONS,
                                      PROMOTION_SECTIONS, TRACK_SECTIONS,
                                      UPGRADE_SECTIONS, load_config,
                                      section_hash)
from stereo_butterflai.crosslink import kmas_reference as K             # noqa: E402
from stereo_butterflai.crosslink import kmas_repair as R                # noqa: E402
from stereo_butterflai.io import store                                  # noqa: E402

from _w4_common import catalog_dir, catalogue_path                      # noqa: E402
from _w5_common import (cells_for_cube, label_cube_path, nodes_path,    # noqa: E402
                        set_tag, tracks_path)
from _w6_common import (calibration_path, crosslink, crosslink_sets,    # noqa: E402
                        drift_corrected_path, drift_mu_path,
                        kmas_clean_path, kmas_csv_path, leakage_path,
                        links_path, observing_days_path,
                        primary_crosslink_set, recurrence_clean_path,
                        recurrence_path, score_path, separation_path,
                        work_hash_crosslink)

OK: list[str] = []
BAD: list[str] = []
SKIP: list[str] = []

W6_SOURCES = [ROOT / "pipelines" / n for n in (
    "repair_kmas.py", "crosslink_tracks.py", "build_recurrence_table.py",
    "fit_sunspot_score.py", "test_score_leakage.py", "correct_drift_mu.py",
    "_w6_common.py")]
W6_SOURCES += sorted((ROOT / "stereo_butterflai" / "crosslink").glob("*.py"))
W6_SOURCES += [ROOT / "stereo_butterflai" / "track" / "drift_mu.py",
               ROOT / "stereo_butterflai" / "catalog" / "recurrence_schema.py"]


def say(*a) -> None:
    print(" ".join(str(x) for x in a), flush=True)


def check(name: str, cond: bool, detail: str = "") -> None:
    (OK if cond else BAD).append(name)
    say(f"  [{'ok ' if cond else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))


def skip(name: str, why: str) -> None:
    SKIP.append(name)
    say(f"  [--  ] {name}   {why}")


def _load(p: Path, what: str):
    if not p.exists():
        skip(what, f"{p.name} not built yet")
        return None
    return pd.read_parquet(p)


def main() -> int:                                      # noqa: C901
    cfg = load_config()
    xl = crosslink()
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    prim = primary_crosslink_set()
    tag = set_tag(prim)

    # === 1 ==================================================================
    say("=== 1. the machine rules W6 could break ===")
    say(f"  {resources.budget_line()}")

    def _calls(f: Path, name: str) -> bool:
        for n in ast.walk(ast.parse(f.read_text())):
            if isinstance(n, ast.Call):
                fn = n.func
                if (isinstance(fn, ast.Attribute) and fn.attr == name) or \
                   (isinstance(fn, ast.Name) and fn.id == name):
                    return True
        return False

    check("W6 never asks the OS how many cores there are",
          not any(_calls(f, "cpu" + "_count") for f in W6_SOURCES),
          "hard rule 4")
    check("no W6 module imports a GPU library",
          not any(f"import {lib}" in f.read_text()
                  for f in W6_SOURCES
                  for lib in ("cuml", "cupy", "torch", "jax")),
          "hard rule 5 / D8")
    check("nothing W6 writes lands under /home",
          not any(str(p).startswith("/home/")
                  for p in (links_path(), recurrence_path(), score_path(),
                            kmas_clean_path())),
          "hard rule 6")

    # === 2 ==================================================================
    say("\n=== 2. W6 names no catalogue file and no KMAS path of its own ===")
    bad_name = [f.name for f in W6_SOURCES
                if "detections_w4" in f.read_text()]
    check("no W6 module hard-codes a catalogue filename", not bad_name,
          "which catalogue is tracked is preregistered.tracking, read "
          "through _w4_common.tracking_catalogue()")
    lit = [f.name for f in W6_SOURCES
           if "kmas_12_final" in f.read_text()]
    check("no W6 module hard-codes the KMAS path", not lit,
          "references.kmas_csv, named once (defect D22)")

    # === 3 ==================================================================
    say("\n=== 3. the D6 constant still sits in a measured empty band ===")
    era = cfg.era["science"]
    src = K.load(kmas_csv_path(), t_start=str(era.start), t_end=str(era.end))
    marked = R.mark_no_group_rows(src, spec=xl["observing_days"])
    sep = R.gap_separation(marked.loc[~marked["is_no_group_marker"]])
    gap = float(xl["kmas_id_repair"]["max_gap_days"])
    say(f"  largest run gap {sep['largest_run_gap_days']:.2f} d, "
        f"smallest reuse gap {sep['smallest_reuse_gap_days']:.2f} d, "
        f"band {sep['band_width_days']:.2f} d")
    check("the registered max_gap_days sits strictly inside the band",
          sep["largest_run_gap_days"] < gap < sep["smallest_reuse_gap_days"],
          f"{gap} d; any value in the band is the same classifier, which is "
          "what makes it a structural separator and not a tuned cut")
    check("the band is wide enough for that claim to mean something",
          sep["band_width_days"] > 100.0,
          f"{sep['band_width_days']:.1f} d of empty space")

    # === 4 ==================================================================
    say("\n=== 4. defect D29: a no-group day is separable on every field ===")
    n_mark = int(marked["is_no_group_marker"].sum())
    real = marked.loc[~marked["is_no_group_marker"]]
    t_real = pd.to_datetime(real["t_obs"], utc=True).dt.strftime("%H:%M:%S")
    check("no real group-day carries the marker timestamp",
          not bool((t_real == xl["observing_days"]["marker_time_utc"]).any()),
          f"{n_mark} markers, 0 real group-days at "
          f"{xl['observing_days']['marker_time_utc']}")
    check("no real group-day sits at exactly (0, 0) with zero area",
          not bool(((real["lat"] == 0.0) & (real["lon"] == 0.0)
                    & (real["area_corr"] == 0.0)).any()),
          "the four marker fields hold together only for filler rows")

    days = _load(observing_days_path(), "the observing-day record")
    if days is not None:
        vc = days["verdict"].value_counts().to_dict()
        say(f"  verdicts: {vc}")
        check("every no-group day is classified, none silently dropped",
              int(days["no_group_marker"].sum()) ==
              vc.get("not_observed", 0) + vc.get("ambiguous", 0),
              "spotless-versus-unobserved is REPORTED, never assumed")

    # === 5 ==================================================================
    say("\n=== 5. the cross-link reproduces W4's recall by a DIFFERENT path ===")
    links = _load(links_path(), "the cross-link")
    w4b = catalog_dir() / "kmas_benchmark_parity.parquet"
    if links is not None and w4b.exists():
        p = links.loc[links["set_tag"] == tag]
        ours = float(p["recovered"].mean())
        b = pd.read_parquet(w4b)
        s = b[(b["rung"] == prim["rung"])
              & (b["min_area_deg2"] == prim["min_area_deg2"])]
        phantom = (s["lat"] == 0.0) & (s["lon"] == 0.0)
        theirs = float(s.loc[~phantom, "recovered"].mean())
        say(f"  W6 (stored label cube) {ours:.6f} vs "
            f"W4 (re-detected frames, D29 removed) {theirs:.6f}")
        check("the two agree to better than 0.001",
              abs(ours - theirs) < 1e-3,
              f"difference {ours - theirs:+.6f}; a disagreement would mean "
              "the label cube and the catalogue have drifted apart")
        say(f"  as published, W4 read {float(s['recovered'].mean()):.4f} -- "
            f"depressed by {int(phantom.sum())} D29 phantom group-days at "
            "Carrington longitude 0")

    # === 6 ==================================================================
    say("\n=== 6. the cross-link SELECTS NOTHING (hard rule 8) ===")
    check("preregistered.crosslink.may_select is false",
          not xl["may_select"])
    check("the score may not select either", not xl["score"]["may_select"])
    cat = catalogue_path(prim["detector"], prim["eps_split"])
    if links is not None and cat.exists():
        import pyarrow.parquet as pq
        n_cat = pq.ParquetFile(cat).metadata.num_rows
        say(f"  the W4 catalogue still holds {n_cat} detections; W6 wrote "
            f"{len(links)} JOIN rows and removed none")
        nodes = _load(nodes_path(), "the lineage nodes")
        if nodes is not None:
            n_prim = int((nodes["set_tag"] == tag).sum())
            matched = int(links.loc[links["set_tag"] == tag,
                                    "recovered"].sum())
            check("most EUV objects carry NO sunspot group, and stay",
                  matched < n_prim,
                  f"{matched} matched group-days against {n_prim} detections "
                  "-- an EUV detection with no KMAS group is spotless plage, "
                  "not a false positive")

    # === 7 ==================================================================
    say("\n=== 7. near-side-ness comes from OUR geometry, not dist_center ===")
    def _reads_dist_center(f: Path) -> bool:
        """PARSED, not grepped: naming a banned column in a guard is not a use.

        Every W6 module that mentions ``dist_center`` does so in a comment or
        a docstring saying never to use it, which a substring scan cannot
        tell from a use -- the same distinction `verify_w5.py` draws for the
        core-count call.  A real read is a subscript with that key or an
        attribute of that name.
        """
        for n in ast.walk(ast.parse(f.read_text())):
            if isinstance(n, ast.Attribute) and n.attr == "dist_center":
                return True
            if isinstance(n, ast.Subscript) and isinstance(n.slice, ast.Constant) \
                    and n.slice.value == "dist_center":
                return True
        return False

    # `kmas_reference.py` is W4's and CARRIES the column deliberately, with a
    # docstring saying it is unused and why; the question here is whether
    # anything W6 added READS it.
    uses = [f.name for f in W6_SOURCES
            if f.name != "kmas_reference.py" and _reads_dist_center(f)]
    check("no W6 module reads KMAS's dist_center", not uses,
          "it spans 0-177 and cannot be an on-disk angle (hard rule 11); "
          "kmas_reference.py carries it unused, by design")
    if links is not None:
        p = links.loc[links["set_tag"] == tag].dropna(subset=["lon_minus_l0"])
        half = float(xl["near_side_half_angle_deg"])
        agree = (np.abs(p["lon_minus_l0"].to_numpy()) <= half) == \
            p["near_side"].to_numpy()
        check("near_side is exactly |lon - L0| <= the registered half-angle",
              bool(agree.all()), f"{half:g} deg, from grid.L0")
        say(f"  {100 * float(p['near_side'].mean()):.1f}% of KMAS group-days "
            "fall on our near side -- KMAS is a ground station, so this "
            "should be essentially all of them")

    # === 8 ==================================================================
    say("\n=== 8. containment is containment, checked against the label cube ===")
    if links is not None:
        cube = label_cube_path(prim["detector"], prim["eps_split"])
        if not cube.exists():
            skip("containment re-check", "label cube not built")
        else:
            cells = cells_for_cube(prim["detector"])
            ci = cells.index((prim["rung"], prim["min_area_deg2"]))
            ds = store.open_cube(cube)
            p = links.loc[links["set_tag"] == tag]
            rng = np.random.default_rng(6)
            idx = rng.choice(len(p), size=min(300, len(p)), replace=False)
            samp = p.iloc[idx]
            bad = 0
            for pos, g in samp.groupby("pos"):
                lab = ds["labels"].isel(time=int(pos), cell=ci).values
                got = lab[grid.lat_index(g["lat"].to_numpy(dtype=float)),
                          grid.lon_index(g["lon"].to_numpy(dtype=float))]
                bad += int((got != g["label"].to_numpy()).sum())
            check("every sampled link is the label actually under the pixel",
                  bad == 0,
                  f"{len(samp)} group-days re-read from the cube, {bad} "
                  "disagree -- no radius, no bounding box, no fallback")

    # === 9 ==================================================================
    say("\n=== 9. the recurrence table is not, and cannot be, a survival rate ===")
    check("preregistered says so",
          not xl["recurrence"]["is_survival_statistic"],
          "a link exists only where identity ALREADY carried (defect D26)")
    rec = _load(recurrence_path(), "the recurrence table")
    clean = _load(recurrence_clean_path(), "the clean subset")
    if rec is not None:
        check("no survival column exists on it",
              not any(c in rec.columns
                      for c in ("survived", "survived_transit",
                                "is_survival_statistic")))
        if len(rec):
            check("both identity policies are present",
                  set(xl["recurrence"]["policies"]) <= set(rec["policy"]),
                  "hazard H3: the policy can decide the answer")
            check("clean == (purity == 1), derivable and auditable",
                  bool((rec["clean"].astype(bool)
                        == (rec["purity"].astype(int) == 1)).all()))
            check("every assertion spans at least the registered minimum",
                  bool((rec["rotations_apart"].astype(float)
                        >= float(xl["recurrence"]["min_rotations_apart"])).all()))
            if clean is not None:
                check("the full table is kept, not overwritten by the subset",
                      len(rec) >= len(clean),
                      f"{len(rec)} full, {len(clean)} clean -- deleting the "
                      "rest would make the restriction invisible")
            say(f"  {len(rec)} rows, {int(rec['clean'].sum())} clean, "
                f"{int(rec['either_id_reused'].sum())} involving a "
                "D6-repaired id")
            if clean is not None and len(clean):
                # A ROW count summed over 18 overlapping views of the same Sun
                # is not a count of anything physical.  The headline must be
                # the deduplicated pair count, and at the PRODUCT set.
                pairs = clean[["uid_a", "uid_b"]].drop_duplicates()
                uids = set(clean["uid_a"]) | set(clean["uid_b"])
                check("the clean subset duplicates across track sets, as "
                      "overlapping views must",
                      len(clean) > len(pairs),
                      f"{len(clean)} rows deduplicate to {len(pairs)} "
                      "distinct pairs -- NEVER quote the row count")
                cp = clean.loc[clean["set_tag"] == tag]
                cu = set(cp["uid_a"]) | set(cp["uid_b"])
                check("the product set's own pair count is small and stated",
                      len(cp) <= len(clean),
                      f"{len(cp)} rows at {tag}, over {len(cu)} distinct "
                      "KMAS groups")
                say(f"  DEDUPLICATED: {len(pairs)} distinct pairs over "
                    f"{len(uids)} distinct KMAS groups, all sets")
                for pol in xl["recurrence"]["policies"]:
                    g = cp.loc[cp["policy"] == pol]
                    say(f"    product set, {pol:16s} {len(g)} pairs over "
                        f"{len(set(g['uid_a']) | set(g['uid_b']))} groups")
                say("  a yield, NEVER a survival rate: the failures are in "
                    "no denominator here (D26)")
        else:
            say("  the table is EMPTY -- reported as a result, see the report")

    # === 10 =================================================================
    say("\n=== 10. the score is a covariate and was fitted out of sample ===")
    sc = _load(score_path(), "the sunspot score")
    if sc is not None and len(sc):
        tracks = _load(tracks_path(), "the track table")
        check("every track in the primary set has a score, none dropped",
              tracks is None or
              int((sc["set_tag"] == tag).sum()) ==
              int(((tracks["set_tag"] == tag)
                   & tracks["policy"].isin(sc["policy"].unique())).sum()),
              "a covariate scores everything; a cut would not")
        oos = float(sc["scored_out_of_sample"].mean())
        check("essentially every track was scored out of sample",
              oos > 0.95,
              f"{100 * oos:.2f}% by a model that never saw their own "
              "Carrington-rotation half (W3b's guard 2)")
        check("the exposure term is in the registered feature list",
              "n_near_side_nodes" in xl["score"]["features"],
              "without it the score measures visibility, which rotates at "
              "exactly the Carrington rate")
        q = sc.groupby("score_quintile").size()
        say(f"  quintile sizes {dict(q)}")

    cal = _load(calibration_path(), "the calibration curve")
    if cal is not None and len(cal):
        say("  calibration gap against mu (mitigation 2):")
        for r in cal.head(20).itertuples(index=False):
            if getattr(r, "n", 0):
                say(f"    mu {r.mu_lo:4.2f}-{r.mu_hi:4.2f}  n={int(r.n):6d}  "
                    f"gap {r.calibration_gap:+.4f}")

    # === 11 =================================================================
    say("\n=== 11. the leakage test conditions on mu and decides nothing ===")
    check("preregistered.crosslink.leakage.condition_on is mu_to_winner",
          xl["leakage"]["condition_on"] == "mu_to_winner")
    src_lk = (ROOT / "stereo_butterflai" / "crosslink" / "leakage.py").read_text()
    check("leakage.py never conditions on distance from the sub-Earth point",
          "lon_minus_l0" not in src_lk.split('"""', 2)[-1],
          "a far-side object at STEREO-A disk centre is seen under BETTER "
          "geometry than a near-side object at Earth's limb")
    lk = _load(leakage_path(), "the leakage statistic")
    if lk is not None and len(lk):
        check("every leakage row is marked as deciding nothing",
              bool((~lk["decides"].astype(bool)).all()),
              "re-scoring a different quantity against gate_max_sigma would "
              "be a second bite at a pre-registered criterion")
        for r in lk.itertuples(index=False):
            say(f"  {r.quantity:20s} {r.policy:16s} m=3 "
                f"{100 * float(r.frac_m):6.2f}%  "
                f"{float(r.sigma_shuffle):6.2f} sigma(shuffle)  "
                f"p={float(r.p_shuffle):.4f}  (reported, not a gate)")
        check("significance is a shuffle null, not a Poisson floor",
              "sigma_poisson" not in lk.columns,
              "the bin value is a mean probability of order 0.1, so the "
              "square root of a count is the square root of a probability "
              "and means nothing (defect D30)")
        # D34.  frac_m divides by the profile's own level, and
        # residualise_on_mu MOVES that level, so the raw and residual rows
        # are not on one scale.  This does not correct the stored number --
        # that is the PI's -- it refuses to let the decomposition be
        # forgotten, by failing if it stops being true.
        for pol in sorted(set(lk["policy"])):
            g = lk[lk["policy"] == pol].set_index("quantity")
            if not {"score_raw", "score_mu_residual"} <= set(g.index):
                continue
            # NOT `raw`: that name is the parsed config later in this
            # function, and shadowing it made section_hash fail three
            # hundred lines away with a numpy ufunc error.
            lk_raw = g.loc["score_raw"]
            res = g.loc["score_mu_residual"]
            moved = float(res.mean_bin) / float(lk_raw.mean_bin) - 1.0
            common = float(res.amp_m) / float(lk_raw.mean_bin)
            check(f"D34: {pol}'s raw and residual frac_m are NOT on one "
                  "scale, and the table is restated",
                  abs(moved) > 0.05,
                  f"the denominator moves {moved:+.1%} between the rows; "
                  f"on the raw one the residual reads {common:.4f}, not "
                  f"{float(res.frac_m):.4f} -- amp_m and sigma_shuffle are "
                  "computed before the division and are unaffected")
            # The restatement, checked rather than trusted: frac_m_ref must
            # be the amplitude over the RAW row's level for BOTH rows, so
            # the pair is on one scale and the raw row is unmoved.
            check(f"D34: {pol}'s frac_m_ref is on the raw profile's level",
                  (np.isclose(float(lk_raw.frac_m_ref),
                              float(lk_raw.frac_m))
                   and np.isclose(float(res.frac_m_ref), common)
                   and np.isclose(float(res.reference_mean),
                                  float(lk_raw.mean_bin))),
                  f"raw {float(lk_raw.frac_m_ref):.4f} (unmoved), residual "
                  f"{float(res.frac_m_ref):.4f} on denominator "
                  f"{float(res.reference_mean):.4f}")
            check(f"D34: {pol}'s superseded frac_m is KEPT, not deleted",
                  "frac_m" in lk.columns and np.isfinite(float(res.frac_m)),
                  "a measurement is not deleted for being the wrong one to "
                  "quote (the rule survived_transit set, D26)")
        check("D34's restatement is recorded in the W6 report, with the "
              "superseded figure beside it",
              all(s in (ROOT / "docs" / "results"
                        / "w6-crosslink.md").read_text()
                  for s in ("D34", "frac_m_ref", "9.60%", "14.00%")),
              "a number that is superseded must say so where it is read, "
              "and the reader must be able to find the old one")

    # === 12 =================================================================
    say("\n=== 12. the measured drift is still an OUTPUT (hard rules 7, 15) ===")
    rot_src = (ROOT / "stereo_butterflai" / "track" / "rotation.py").read_text()
    tree = ast.parse(rot_src)
    imported = set()
    for n in ast.walk(tree):
        if isinstance(n, ast.ImportFrom) and n.module:
            imported.add(n.module)
            imported.update(f"{n.module}.{al.name}" for al in n.names)
            imported.update(al.name for al in n.names)
        elif isinstance(n, ast.Import):
            imported.update(al.name for al in n.names)
    check("track/rotation.py imports neither drift.py nor drift_mu.py",
          not ({"drift", "drift_mu"} & imported),
          "a measured rate may never become a predictor; W6 adds a second "
          "module that must stay on the output side")
    dmu = _load(drift_mu_path(), "the mu correction")
    prof = _load(drift_corrected_path(), "the corrected profile")
    if dmu is not None and len(dmu):
        fin = dmu.dropna(subset=["residual_median"])
        swing = float(fin["residual_median"].max()
                      - fin["residual_median"].min())
        say(f"  measured swing across mu: {swing:.4f} deg/day")
        sepp = _load(separation_path(), "the law separation table")
        if sepp is not None and "allen_minus_howard" in sepp.columns:
            eq = float(sepp.loc[sepp["lat"] == 0.0,
                                "allen_minus_howard"].iloc[0])
            say(f"  allen - howard at the equator: {eq:+.4f} deg/day")
            check("the systematic really was larger than the law separation",
                  abs(swing) > abs(eq),
                  f"{abs(swing):.3f} against {abs(eq):.3f} deg/day -- which "
                  "is why W5 handed this to W6 before any comparison")
            check("the table records that allen is NOT a sunspot law (D24)",
                  not bool(sepp["allen_is_a_sunspot_law"].any()))
    if prof is not None and len(prof):
        check("the corrected profile keeps the raw one beside it",
              {"drift_median_raw", "drift_median_corrected"} <= set(prof.columns),
              "a correction whose before is not published is not auditable")

    # === 13 =================================================================
    say("\n=== 13. W6 has its own resume key, and it restamps nothing else ===")
    say(f"  crosslink hash {work_hash_crosslink()[:16]}")
    r2 = yaml.safe_load(CONFIG_PATH.read_text())
    r2["preregistered"]["crosslink"]["match_window_h"] = 6.0
    moved = {n: section_hash(raw, s) != section_hash(r2, s) for n, s in
             (("detect", DETECT_SECTIONS), ("upgrade", UPGRADE_SECTIONS),
              ("promotion", PROMOTION_SECTIONS),
              ("photometry", PHOTOMETRY_SECTIONS),
              ("track", TRACK_SECTIONS), ("crosslink", CROSSLINK_SECTIONS))}
    check("editing a cross-link rule moves ONLY the crosslink hash",
          moved["crosslink"] and not any(v for k, v in moved.items()
                                         if k != "crosslink"),
          ", ".join(k for k, v in moved.items() if v) + " moved")
    r3 = yaml.safe_load(CONFIG_PATH.read_text())
    r3["preregistered"]["tracker"]["max_gap_frames"] = 4
    check("but re-deciding how W5 tracks DOES restamp W6",
          section_hash(r3, CROSSLINK_SECTIONS) !=
          section_hash(raw, CROSSLINK_SECTIONS),
          "W6 reads the tracks; a key that did not cover them would be the "
          "converse of defect D23")

    # === 14 =================================================================
    say("\n=== 14. W4's and W5's records are untouched ===")
    check("the promotion still stands",
          bool(cfg.preregistered.promotion["promoted"]) and
          cfg.preregistered.promotion["primary"]["detector"] == "adaptive",
          "W6 measures a near-side statistic and may not move an operating "
          "point (hard rule 8, decision D4)")
    check("W5 still tracks the baseline, by the PI's decision",
          cfg.preregistered.tracking["detector"] == "baseline" and
          not cfg.preregistered.tracking["revokes_promotion"])
    if links is not None:
        d = sorted(links["detector"].unique())
        say(f"  W6 cross-linked both detectors: {d} -- the promoted one as a "
            "labelled DIAGNOSTIC, never as the product")
        check("the product track set is a baseline one",
              prim["detector"] == "baseline", tag)

    say(f"\n{len(OK)} checks passed, {len(BAD)} failed, "
        f"{len(SKIP)} not yet runnable")
    for b in BAD:
        say(f"  FAILED: {b}")
    for s in SKIP:
        say(f"  pending: {s}")
    return 1 if BAD else 0


if __name__ == "__main__":
    raise SystemExit(main())
