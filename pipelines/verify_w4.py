#!/usr/bin/env python
"""Cross-check W4 against things W4 did not write.

The pytest suite is synthetic by discipline, so it proves the RULES.  This
proves the PRODUCTS, against data and code outside the W4 stage chain: the raw
cube, W3b's fitted epsilon and its object shards, the W2 ephemeris, the W0
synthetic fixture with ground truth, and the external KMAS reference.

Checks are added as the stages land, so a partial run reports what exists and
says plainly what does not.

    python pipelines/verify_w4.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent

#: Values the W4 report quotes that are NOT W4 measurements, each with its
#: source.  Listing them here rather than widening the regex keeps the check
#: strict: anything not on this list must be printed by a script.
W4_HISTORICAL = {
    # OUTLINE section 4, measured during scoping before this code existed.
    "22", "13",
    # The W3b gate verdict this catalogue inherits (its report, section 5).
    "1.60",
    # Published EUV-to-sunspot excess: SPoCA and SMARP, OUTLINE section 7.
    "190", "37", "6063", "51",
    # The sibling repo's own F2 figure, quoted for comparison with our 1.07%.
    "1.30",
    # W3/W3b numbers reproduced here through a different code path; printed
    # by w3_report_numbers.py, not by W4's.
    "11.20", "4.99", "0.9302", "1.8515", "0.251", "1245", "1201",
    # Machine constants from resources.budget_line(), printed by check 1.
    "1007", "49.6", "50.0",
    # The pre-registered upgrade ladder, config/project.yaml.
    "2.5", "3.0", "3.5", "0.5",
    # Literature identifiers for the upgrade's source (defect D24): the arXiv
    # id and the ApJ volume of the paper it is NOT.  Not measurements.
    "2609.00225", "977", "1538", "4357", "8636",
    # Section and defect numbers, and the hash the restart moved FROM.
    "e016d622",
}
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai import resources                                    # noqa: E402
from stereo_butterflai.config import (DETECT_SECTIONS, GEOMETRY_SECTIONS,  # noqa: E402
                                      INGEST_SECTIONS, PHOTOMETRY_SECTIONS,
                                      PHOTOMETRY_Q_SECTIONS, load_config,
                                      _machine_cores, _machine_memory_gb,
                                      section_hash)
from stereo_butterflai.io import store                                     # noqa: E402
from stereo_butterflai.photometry import condition, quantile_eps as qe     # noqa: E402
from stereo_butterflai.runstate import read_ledger                         # noqa: E402

from _w3_common import (cube_path, geometry_cube_path,
                        science_frames, work_hash_q)     # noqa: E402
from _w4_common import (all_cells, catalog_dir, condq_cube_path,          # noqa: E402
                        detect_dir, excluded_cells, kmas_csv_path,
                        licensed_cells, primary_cell,
                        promoted_primary_cell, quantile_model_path_w4,
                        tracking_catalogue, work_hash_promoted,
                        work_hash_track, work_hash_upgrade, work_hash_w4)

OK: list = []
BAD: list = []
SAID: list = []


def say(*a) -> None:
    t = " ".join(str(x) for x in a)
    SAID.append(t)
    print(t, flush=True)


def check(name: str, cond: bool, detail: str = "") -> None:
    (OK if cond else BAD).append(name)
    say(f"  [{'ok ' if cond else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))


def main() -> int:
    cfg = load_config()
    whash = work_hash_w4()
    # The cubes are W3b's field materialised, so they key on W3b's hash --
    # not W4's.  Reading them under `whash` would report every cube stale
    # the moment W4 edits a block the cube stage never reads.
    chash = work_hash_q()

    # === 1 ==================================================================
    say("=== 1. the shared-machine budget is within the PI's 50% ===")
    cores, mem = _machine_cores(), _machine_memory_gb()
    w, m = resources.worker_count(), resources.memory_cap_gb()
    say(f"  {resources.budget_line()}")
    say(f"  machine: {cores} cores, {mem:.0f} GB")
    check("workers are at most half the cores", w <= cores // 2,
          f"{w} of {cores} = {100 * w / cores:.1f}%")
    check("the memory cap is at most half the RAM", m <= mem / 2,
          f"{m:.0f} of {mem:.0f} GB = {100 * m / mem:.1f}%")
    check("the GPU ceiling is recorded but not spent",
          resources.use_gpu() is False and resources.max_gpus() == 2,
          f"use_gpu={resources.use_gpu()}, ceiling {resources.max_gpus()}")

    # === 2 ==================================================================
    say("\n=== 2. adding W4 restamped no earlier product ===")
    say("  a stage's ledger keys on the sections THAT STAGE reads, so a W4")
    say("  pre-registration must not declare W1/W2/W3/W3b products stale.")
    live = {"ingest": section_hash(cfg.raw, INGEST_SECTIONS),
            "geometry": section_hash(cfg.raw, GEOMETRY_SECTIONS),
            "photometry": section_hash(cfg.raw, PHOTOMETRY_SECTIONS),
            "photometry_q": section_hash(cfg.raw, PHOTOMETRY_Q_SECTIONS)}
    for n, h in live.items():
        say(f"    {n:14s} {h[:16]}")
    say(f"    {'detect':14s} {whash[:16]}   (new)")

    # STALENESS IS A LEDGER QUESTION, NOT A MANIFEST QUESTION.  A manifest's
    # `section_hashes` block is a SNAPSHOT of the config when that product was
    # built -- that is what provenance means -- so it is expected to differ
    # once a *_SECTIONS tuple is later narrowed.  What must never differ is a
    # stage's OWN resume key: a ledger row carrying the live hash is what
    # "this work is already done" actually means.
    ledgers = [
        ("ingest",       ROOT / "data/cubes/euv304_harvest_0p4.zarr.ingest_done.jsonl",
         section_hash(cfg.raw, INGEST_SECTIONS)),
        ("clv_stack",    ROOT / "data/photometry/.clv_done.jsonl",      live["photometry"]),
        ("conditioned",  ROOT / "data/photometry/.condition_done.jsonl", live["photometry"]),
        ("h1 (W3 gate)", ROOT / "data/photometry/.h1_done.jsonl",       live["photometry"]),
        ("clv_quantiles", ROOT / "data/photometry/.clvq_done.jsonl",    live["photometry_q"]),
        ("h1q (W3b gate)", ROOT / "data/photometry/.h1q_done.jsonl",    live["photometry_q"]),
    ]
    stale = []
    for name, path, want in ledgers:
        if not path.exists():
            say(f"    {name:16s} (no ledger)")
            continue
        n = len(read_ledger(path, want))
        say(f"    {name:16s} {n:5d} frames current under {want[:8]}")
        if n == 0:
            stale.append(name)
    check("every earlier stage's ledger is current under the live hash",
          not stale, f"{', '.join(stale)} has no current rows" if stale
          else "W4 declared nothing stale")

    # The historical snapshots, reported rather than failed.
    import json
    snaps = {}
    for man in sorted(ROOT.glob("data/**/*.manifest.json")):
        try:
            d = json.loads(man.read_text())
        except ValueError:
            continue
        for key, got in (d.get("section_hashes") or {}).items():
            if key in live and got != live[key]:
                snaps.setdefault((key, got[:12]), []).append(man.name)
    for (key, got), names in sorted(snaps.items()):
        say(f"  note: {len(names)} manifest(s) record {key}={got}, built before "
            f"INGEST_SECTIONS was narrowed to its dotted leaf")
        say(f"        ({', '.join(sorted(names))}) -- a provenance snapshot, "
            f"not a stale product; the ingest ledger itself is current above")

    # === 3 ==================================================================
    say("\n=== 3. the restricted ladder is what the PI licensed ===")
    lic, exc, pri = licensed_cells(), excluded_cells(), primary_cell()
    say(f"  licensed {lic}")
    say(f"  excluded {exc}   (failed the W3b gate at 1.60 sigma)")
    say(f"  primary  {pri['rung']}x / {pri['min_area_deg2']} deg2, "
        f"{pri['detector']} detector, {pri['eps_split']} epsilon")
    grid_cells = {(r, a) for r in map(float, cfg.preregistered.threshold_ladder)
                  for a in map(float, cfg.preregistered.min_area_deg2)}
    check("licensed + excluded is exactly the ladder x floor grid",
          set(lic) | set(exc) == grid_cells and not (set(lic) & set(exc)),
          f"{len(lic)} licensed + {len(exc)} excluded = {len(grid_cells)}")
    check("the primary cell is one of the licensed five",
          (pri["rung"], pri["min_area_deg2"]) in set(lic))
    check("the gate threshold was not relaxed for W4",
          cfg.preregistered.gate_max_sigma == 1.0,
          f"gate_max_sigma = {cfg.preregistered.gate_max_sigma}")

    # === 4 ==================================================================
    say("\n=== 4. the conditioned_q cubes are bitwise the function of record ===")
    say("  epsilon is the small model; the cube is a convenience.  If the two")
    say("  ever disagree, every W4 number is about the cube and not the model.")
    sci = science_frames()
    rng = np.random.default_rng(11)
    for split in ("parity", "all"):
        path = condq_cube_path(split)
        if not path.exists():
            say(f"  ({split}: {path.name} does not exist yet)")
            continue
        led = detect_dir() / f".condq_{split}_done.jsonl"
        done = read_ledger(led, chash)
        names = ("even", "odd") if split == "parity" else ("all",)
        models = {n: qe.QuantileEfficiency.read(quantile_model_path_w4(n))
                  for n in names}
        out = store.open_cube(path)
        cube = store.open_cube(cube_path())
        geom = store.open_cube(geometry_cube_path())
        from condition_cube import observer_wide, states_of
        from condition_cube_q import _rotation_of, model_for
        wide = observer_wide()

        idx = list(rng.choice(sci.index, 9, replace=False))
        idx += list(sci[sci.one_observer].index)        # all three, explicitly
        worst = 0.0
        for ix in idx:
            r = sci.loc[ix]
            i = int(r.frame_index)
            frame = cube.euv304.isel(time=i).values
            if bool(r.one_observer):
                row = wide[wide.t_obs == r.t_obs]
                mu, _w, _i = condition.frame_geometry(
                    states_of(row.iloc[0]), frame, one_observer=True,
                    rule=cfg.preregistered.winner_rule)
            else:
                mu = geom.mu.isel(time=i).values
            c, _ = qe.conditioned_frame_q(
                frame, mu, float(r.quiet_sun),
                model_for(models, split, _rotation_of(r)))
            d = np.abs(c.astype("float64")
                       - out.contrast.isel(time=i).values.astype("float64"))
            if np.isfinite(d).any():
                worst = max(worst, float(np.nanmax(d)))
        check(f"{split}: the stored cube is bitwise conditioned_frame_q",
              worst == 0.0,
              f"{len(idx)} frames incl. all 3 one-observer, worst |diff| {worst:.3e}")
        check(f"{split}: every science frame is conditioned",
              len(done) == len(sci), f"{len(done)} of {len(sci)}")

    # === 5 ==================================================================
    say("\n=== 5. no frame was conditioned by a model that saw it ===")
    led = detect_dir() / ".condq_parity_done.jsonl"
    rows = None
    if not led.exists():
        say("  (the parity cube does not exist yet)")
    else:
        rows = pd.DataFrame(list(read_ledger(led, chash).values()))
        if rows.empty or "rotation" not in rows.columns:
            check("carrington_rotation_parity really is out of sample", False,
                  "the parity cube ledger is empty under the live cube hash")
            rows = None
    if rows is not None and led.exists():
        bad = [(int(r.frame_index), int(r.rotation), r.eps_split_used)
               for _, r in rows.iterrows()
               if r.eps_split_used == ("even" if int(r.rotation) % 2 == 0 else "odd")]
        rot = sorted(rows.rotation.unique())
        say(f"  {len(rows)} frames over {len(rot)} rotations, {rot[0]}..{rot[-1]}")
        say(f"  conditioned by: {rows.eps_split_used.value_counts().to_dict()}")
        check("carrington_rotation_parity really is out of sample", not bad,
              f"{len(bad)} frames used their own half" if bad
              else "0 frames used the model fitted on their own half")

        # The parity rule here must be the rule the GATE scored under.
        import test_h1_q as w3b
        from condition_cube_q import model_for as w4_model_for

        class _M:
            def __init__(s, k): s.split = k
        fake = {"even": _M("even"), "odd": _M("odd")}
        agree = all(w4_model_for(fake, "parity", int(r)).split
                    == w3b.model_for(fake, int(r)).split for r in rot)
        check("W4's parity rule is W3b's parity rule", agree,
              f"agreed on all {len(rot)} rotations in the window")

    # === 6 ==================================================================
    say("\n=== 6. parity and all are different fields, and by how much ===")
    pp, pa = condq_cube_path("parity"), condq_cube_path("all")
    if not (pp.exists() and pa.exists()):
        say("  (both cubes are needed; one is missing)")
    else:
        a = store.open_cube(pp).contrast
        b = store.open_cube(pa).contrast
        idx = list(rng.choice(sci.frame_index.to_numpy(), 24, replace=False))
        diffs, rels = [], []
        for i in idx:
            x = a.isel(time=int(i)).values.astype("float64")
            y = b.isel(time=int(i)).values.astype("float64")
            ok = np.isfinite(x) & np.isfinite(y)
            if not ok.any():
                continue
            diffs.append(float(np.nanmax(np.abs(x[ok] - y[ok]))))
            rels.append(float(np.nanmedian(np.abs(x[ok] - y[ok])
                                           / np.maximum(np.abs(y[ok]), 1e-6))))
        say(f"  over {len(diffs)} frames: worst |parity - all| {max(diffs):.4f}, "
            f"median relative difference {100 * float(np.median(rels)):.3f}%")
        check("the two splits are genuinely different fields",
              max(diffs) > 0, "if identical, the parity split did nothing")
        check("but they agree to better than 5% in the median",
              float(np.median(rels)) < 0.05,
              "a larger gap would mean the half-sample fits disagree, which "
              "verify_w3b measured at 0.0201 median over all (q, lat)")

    # === 7 ==================================================================
    say("\n=== 7. the hardened detector reproduces W3b's own objects ===")
    say("  PI decision D1 says the gate's verdict transfers VERBATIM because")
    say("  this is literally the detector the gate was run on.  That is a")
    say("  claim about objects, so it is checked against objects: W3b's own")
    say("  shards, written by a different pipeline on a differently-computed")
    say("  field.  Any difference means the rule changed and the W3b gate no")
    say("  longer applies to this catalogue.")
    from _w4_common import object_shard_dir
    w3b_dir = ROOT / "data/photometry/h1q_shards"
    ours = sorted(object_shard_dir().glob("obj_parity_*.parquet"))
    if not ours or not w3b_dir.exists():
        say("  (no W4 shards yet, or no W3b shards to compare against)")
    else:
        rng2 = np.random.default_rng(23)
        sample = [ours[i] for i in rng2.choice(len(ours),
                                               min(60, len(ours)), replace=False)]
        bad, checked, worst_area = [], 0, 0.0
        for f in sample:
            i = int(f.stem.split("_")[-1])
            w4 = pd.read_parquet(f)
            ref = w3b_dir / f"objq_{i:05d}.parquet"
            if not ref.exists():
                continue
            w3b = pd.read_parquet(ref)
            w3b = w3b[w3b.variant == "conditioned_q"]
            for rung, floor in all_cells():
                a = w4[(w4["rung"] == rung) & (w4["min_area_deg2"] == floor)]
                # W3b detected once per rung and applied the area floor at
                # aggregation; detect() labels BEFORE the floor, so filtering
                # afterwards is equivalent -- which is what this proves.
                b = w3b[(w3b["rung"] == rung) & (w3b["area_deg2"] >= floor)]
                checked += 1
                if len(a) != len(b):
                    bad.append(f"frame {i} {rung}x/{floor:.0f}: "
                               f"{len(a)} vs {len(b)}")
                    continue
                if len(a):
                    d = np.abs(np.sort(a["area_deg2"].to_numpy())
                               - np.sort(b["area_deg2"].to_numpy()))
                    worst_area = max(worst_area, float(d.max()))
        check("W4's objects ARE W3b's objects, so the gate transfers",
              not bad and worst_area < 1e-9,
              f"{checked} (frame, cell) comparisons over {len(sample)} frames, "
              f"worst |area diff| {worst_area:.1e}"
              if not bad else f"{len(bad)} mismatches, e.g. {bad[0]}")

    # === 8 ==================================================================
    say("\n=== 8. the one-observer wedge is masked, and it mattered ===")
    led = detect_dir() / ".detect_parity_done.jsonl"
    if not led.exists():
        say("  (no detection ledger yet)")
    else:
        rows = pd.DataFrame(list(read_ledger(led, whash).values()))
        wk = rows[rows.wedge_finite_masked > 0] if "wedge_finite_masked" in rows \
            else rows.iloc[:0]
        for _, w in wk.iterrows():
            say(f"    {w.t_obs[:10]}: {int(w.wedge_finite_masked)} FINITE pixels "
                f"removed from a region no observer imaged")
        check("the wedge mask is not dead code", len(wk) > 0,
              f"{len(wk)} frames had finite pixels inside the predicted-"
              f"unobserved wedge; most of it was already NaN, but not all")
        n_flag = int((rows.qc_flags.apply(len) > 0).sum())
        say(f"  {n_flag} of {len(rows)} frames carry a QC flag "
            f"(flagged and kept, never dropped)")

        # No object may sit inside a masked wedge.
        from stereo_butterflai import grid
        from stereo_butterflai.detect import qc as dqc
        from condition_cube import observer_wide as _ow, states_of as _so
        wide2 = _ow()
        inside = 0
        for _, r in sci[sci.one_observer].iterrows():
            i = int(r.frame_index)
            f = object_shard_dir() / f"obj_parity_{i:05d}.parquet"
            if not f.exists():
                continue
            raw = store.open_cube(cube_path())
            frame = raw.euv304.isel(time=i).values
            row = wide2[wide2.t_obs == r.t_obs]
            st = _so(row.iloc[0])
            _mu, _w, info = condition.frame_geometry(
                st, frame, one_observer=True,
                rule=cfg.preregistered.winner_rule)
            mask = dqc.wedge_mask(st, missing=info["missing"],
                                  cutoff_deg=info["cutoff_deg"])
            lon = grid.working_lon()
            d = pd.read_parquet(f)
            for L in d["lon"].to_numpy():
                c = int(np.argmin(np.abs(grid.lon_delta(lon, L))))
                if mask[0, c]:
                    inside += 1
        check("no detected object sits in a region nobody imaged", inside == 0,
              f"{inside} object centroids inside a masked wedge")

    # ------------------------------------------------------------------
    say("\n9. the KMAS reference, recomputed from the CSV")
    # ------------------------------------------------------------------
    from stereo_butterflai.crosslink import kmas_reference as kr   # noqa: PLC0415
    csv = kmas_csv_path()
    sci3 = science_frames()
    kmas = kr.load(csv, t_start=sci3.t_obs.min(), t_end=sci3.t_obs.max())
    st = kr.describe(kmas)
    say(f"   {st['group_days']} group-days, {st['unique_groups']} groups, "
        f"{st['distinct_days']} days over the frame span "
        f"({sci3.t_obs.min()} .. {sci3.t_obs.max()})")
    say(f"   {st['mean_groups_per_day']:.2f} groups/day mean, "
        f"{st['median_groups_per_day']:.0f} median, "
        f"{st['max_groups_per_day']} max; lat "
        f"{st['lat_min']:.1f} .. {st['lat_max']:.1f}")
    # Bounded by the FRAME SPAN, not by calendar days.  Truncating at midnight
    # on the era's last day drops 6 group-days that the last frame (12:06 UTC)
    # can still match -- which is where the planning numbers 7452/1424/1293
    # came from.  Stated here so the two cannot be confused later.
    cal = kr.describe(kr.load(csv, t_start="2011-02-01", t_end="2014-08-18"))
    say(f"   calendar-day truncation would give {cal['group_days']}/"
        f"{cal['unique_groups']}/{cal['distinct_days']} instead")
    check("the reference covers effectively every day of the window",
          st["distinct_days"] > 0.95 * 0.5 * len(sci3),
          f"{st['distinct_days']} days against {len(sci3)} 12-h frames")
    check("every group carries a position in range",
          bool(kmas['lat'].between(-90, 90).all()
               and kmas['lon'].between(0, 360).all()),
          f"lat {st['lat_min']:.1f}..{st['lat_max']:.1f}")

    # ------------------------------------------------------------------
    say("\n10. KMAS longitudes agree with OUR Carrington, and dist_center "
        "is not used")
    # ------------------------------------------------------------------
    # The real test of the convention.  KMAS is a near-side survey, so every
    # group it records must have been on the Earth-facing hemisphere at the
    # moment of observation.  Computed with grid.L0 -- SPICE, never the
    # closed form (hard rule 11, D9).  If KMAS's longitude were in another
    # convention, or offset, this fraction would collapse; it is the check
    # that the two catalogues speak the same coordinate.
    sep = np.abs(grid.lon_delta(kmas["lon"].to_numpy(),
                                np.array([grid.L0(t) for t in kmas["t_obs"]])))
    near = float((sep <= 90.0).mean())
    say(f"   {100*near:.2f}% of group-days lie within 90 deg of OUR sub-Earth "
        f"longitude; p99 separation {np.percentile(sep, 99):.1f} deg")
    check("KMAS Carrington longitude agrees with grid.L0", near > 0.99,
          f"only {100*(1-near):.2f}% sit past the limb, and the p99 at "
          f"{np.percentile(sep, 99):.1f} deg hugs it as a near-side survey must")

    # dist_center runs 0-177, which cannot be an on-disk angle (the maximum
    # is 90).  W4 does not try to settle its definition; it records that the
    # column is unusable as geometry and that nothing reads it.
    dc = kmas["dist_center"]
    say(f"   dist_center spans {np.nanmin(dc):.1f}..{np.nanmax(dc):.1f} "
        f"({100*dc.isna().mean():.1f}% NaN) -- not an on-disk angle, "
        f"so visibility comes from W2's ephemeris instead")
    check("dist_center is never used as geometry",
          "dist_center" not in (ROOT / "pipelines" / "benchmark_kmas.py"
                                ).read_text().split("def main")[1],
          "benchmark_kmas.py's main loop never reads the column")

    # D6 / F2, measured rather than cited.
    span = kmas.groupby("group_id")["t_obs"].agg(lambda x: x.max() - x.min())
    reused = span[span > pd.Timedelta(days=27.2753)]
    say(f"   defect D6: {len(reused)} of {kmas['group_id'].nunique()} ids span "
        f"more than one rotation, touching "
        f"{100*kmas['group_id'].isin(reused.index).mean():.2f}% of group-days "
        f"(sibling repo F2 quotes 1.30%)")
    check("the benchmark never keys on group_id",
          "group_id" not in (ROOT / "stereo_butterflai" / "crosslink"
                             / "benchmark.py").read_text().split(
                                 "def recover")[1].split("def summarise")[0],
          "benchmark.recover matches on (lon, lat) alone")

    # ------------------------------------------------------------------
    say("\n11. the catalogue against numbers W4 did not produce")
    # ------------------------------------------------------------------
    cat = catalog_dir() / "detections_w4_parity.parquet"
    if not cat.exists():
        say("   (the catalogue is not built yet)")
    else:
        d = pd.read_parquet(cat, columns=["frame_index", "rung",
                                          "min_area_deg2", "area_deg2",
                                          "primary", "licensed"])
        prim = d[d["primary"]]
        per_frame = len(prim) / prim["frame_index"].nunique()
        # OUTLINE section 4 records the SCOPING baseline at this same cell:
        # 13 objects/frame on byte-scaled PNGs at 6 h cadence, and 22 at
        # native FITS resolution.  Neither is a target -- they are
        # independent measurements made before any of this code existed, so
        # agreeing with them to tens of percent is the sanity check, and
        # DISagreeing by a factor would mean the detector changed meaning.
        say(f"   primary cell: {per_frame:.1f} objects/frame over "
            f"{prim['frame_index'].nunique()} frames")
        say(f"   scoping measured 22 at native FITS resolution and 13 on "
            f"byte-scaled PNGs, same rung and floor")
        say(f"   ratio to the native-FITS figure: {per_frame/22:.2f}x")
        check("object counts agree with the scoping measurement",
              0.5 < per_frame / 22 < 2.0,
              f"{per_frame:.1f} against 22; conditioning flattens the limb, "
              f"so slightly MORE regions clear a relative threshold -- a "
              f"factor would mean the rule changed meaning")

        # The area floor is a floor, per cell, in the cell's own units.
        viol = sum(int((g["area_deg2"] < f - 1e-9).sum())
                   for (_r, f), g in d.groupby(["rung", "min_area_deg2"]))
        check("every object clears its OWN cell's area floor", viol == 0,
              f"{viol} objects below their floor")

        # The restriction is visible in the product, not just in prose.
        exc = d[~d["licensed"]]
        say(f"   the excluded cell carries {len(exc)} rows, all flagged "
            f"licensed=False and excluded from `primary`")
        check("1.6x / 4 deg2 is kept and flagged, never deleted",
              len(exc) > 0 and not bool(exc["primary"].any()),
              "deleting it would make the restriction unauditable in W8")

    # ------------------------------------------------------------------
    say("\n12. the KMAS benchmark measures recall, and only recall")
    # ------------------------------------------------------------------
    bench = catalog_dir() / "kmas_benchmark_parity.parquet"
    if not bench.exists():
        say("   (the benchmark has not been run yet)")
    else:
        b = pd.read_parquet(bench)
        pb = b[(b["rung"] == 1.9) & (b["min_area_deg2"] == 15.0)]
        uniq = len(pb.drop_duplicates(["t_obs", "lon", "lat"]))
        say(f"   primary cell: {len(pb)} verdicts over {uniq} distinct "
            f"group-days, recall {pb['recovered'].mean():.4f}")
        check("no group-day is counted twice", len(pb) == uniq,
              "nearest-frame assignment, so a 12 h cadence cannot "
              "double-weight a group inside a +/-12 h window")
        check("a recovered group sits in an object with real area",
              bool(pb.loc[pb["recovered"], "object_area_deg2"].gt(0).all())
              and bool(pb.loc[~pb["recovered"],
                              "object_area_deg2"].isna().all()),
              "containment and area agree, so neither can be a stale column")

        # The ratio, printed WITH its interpretation, because the number on
        # its own invites the one wrong conclusion W4 most needs to avoid.
        gpf = len(pb) / pb["t_obs"].nunique()
        cat2 = catalog_dir() / "detections_w4_parity.parquet"
        if cat2.exists():
            dd = pd.read_parquet(cat2, columns=["frame_index", "primary"])
            opf = int(dd["primary"].sum()) / dd["frame_index"].nunique()
            say(f"   {opf:.1f} EUV objects/frame against {gpf:.2f} sunspot "
                f"groups/frame = {opf/gpf:.2f} : 1")
            say(f"   this is RECALL's denominator, NOT a false-positive rate: "
                f"EUV 304 A regions include spotless plage, and the published "
                f"excess is 2-5x (SPoCA 190 EUV vs 37 NOAA; 51% of 6063 SMARP "
                f"regions carry no NOAA number)")
            check("the EUV-to-sunspot excess is the published one",
                  2.0 <= opf / gpf <= 5.0,
                  f"{opf/gpf:.2f}x, inside the published 2-5x")

        # Recall against emission angle is the completeness curve W9 reads.
        # Flat is the result; it is reported, not smoothed.
        from stereo_butterflai.crosslink import benchmark as bm  # noqa: PLC0415
        summ = bm.summarise(pb, by="mu_to_winner",
                            bins=np.array([0.0, 0.2, 0.4, 0.6, 0.8, 1.0]))
        rng_ = summ.loc[summ["n"] > 0, "recall"]
        say(f"   recall vs emission angle to the winner spans "
            f"{rng_.min():.4f}..{rng_.max():.4f} over 5 bins -- nearly flat, "
            f"which is what W9's selection function needs to know")
        check("recall is reported against mu, never against longitude",
              "mu_to_winner" in b.columns,
              "the near side rotates at exactly the Carrington rate, so "
              "recall against longitude is confounded by construction")

    # ------------------------------------------------------------------
    say("\n13. every bolded number in the W4 report is printed by a script")
    # ------------------------------------------------------------------
    # The same arrangement as verify_w3 check 9, which caught six loose
    # numbers in the W3b report.  A number the reader cannot reproduce is a
    # number nobody can check, so the report may only bold what a committed
    # script prints.
    import re           # noqa: PLC0415
    import subprocess   # noqa: PLC0415
    rep = ROOT / "docs" / "results" / "w4-detection.md"
    if not rep.exists():
        say("   (the W4 report does not exist yet)")
    else:
        corpus = "\n".join(SAID)
        for src in (ROOT / "pipelines" / "w4_report_numbers.py",):
            if src.exists():
                corpus += subprocess.run([sys.executable, str(src)],
                                         capture_output=True,
                                         text=True).stdout
        # Dates are not claims; thousands separators in prose are the report's
        # own typography and must be compared without them.
        text = re.sub(r"\d{4}-\d{2}-\d{2}", " ", rep.read_text())
        corpus_n = corpus.replace("\u202f", "").replace(",", "")
        quoted = set()
        # NOT [^*]+ : a single-asterisk italic anywhere in the document
        # (*verbatim*, *not* alike) stops that class from spanning, the
        # matcher re-syncs on the wrong asterisks, and every bold AFTER it is
        # silently dropped.  That bug hid 51 of this report's 130 numbers --
        # a check quietly testing two thirds of what it claimed.
        for m in re.finditer(r"\*\*(.+?)\*\*", text, re.S):
            chunk = m.group(1).replace("\u202f", "").replace(",", "")
            for t in re.findall(r"\d+\.\d+|\d{3,}", chunk):
                quoted.add(t)
        missing = sorted(t for t in quoted
                         if t not in corpus_n and t not in W4_HISTORICAL)
        say(f"   {len(quoted)} distinct bolded numbers; "
            f"{len(quoted) - len(missing)} printed by a committed script")
        if missing:
            say(f"   not printed: {missing}")
        check("every bolded number in w4-detection.md is printed by a script",
              not missing, f"{len(missing)} missing" if missing else "")
        say(f"   {len(W4_HISTORICAL)} further values are history or come from "
            f"the literature, and are listed with their source in this script")

    # ------------------------------------------------------------------
    say("\n14. every report shows the figures it has")
    # ------------------------------------------------------------------
    # Cross-cutting, so it lives in the newest verifier and scans them all.
    # Two real faults motivated it, both invisible to every other check:
    # the W3b report named `g01`-`g04` in prose but embedded none of them,
    # and its one directory link pointed at a directory that did not exist
    # because make_w3b_figures.py wrote to output/ instead of docs/.  A
    # report that silently shows no figures still passes every number check.
    figs_root = ROOT / "docs" / "results" / "figures"
    missing, empty = [], []
    for rep2 in sorted((ROOT / "docs" / "results").glob("w*.md")):
        text2 = rep2.read_text()
        embeds = re.findall(r"!\[[^\]]*\]\(([^)]+)\)", text2)
        links = re.findall(r"(?<!\!)\[[^\]]*\]\((figures/[^)]+)\)", text2)
        for t in embeds + links:
            if not (rep2.parent / t).exists():
                missing.append(f"{rep2.name} -> {t}")
        # Which figure directory is this report's own?  The one its links
        # name, so a report with no figures at all is not penalised.
        own = {t.split("/")[1] for t in links + embeds if t.startswith("figures/")}
        for d in own:
            if (figs_root / d).is_dir() and not embeds:
                empty.append(f"{rep2.name} links figures/{d}/ but embeds none")
        say(f"   {rep2.name:46s} {len(embeds)} embedded, "
            f"{len(links)} directory link(s)")
    check("every figure path in every report resolves", not missing,
          "; ".join(missing) if missing else
          "no report points at a figure the repo does not carry")
    check("every report with a figure directory actually shows a figure",
          not empty,
          "; ".join(empty) if empty else
          "naming a figure in prose is not showing it")

    # ------------------------------------------------------------------
    say("\n15. stage 5: the upgrade's objects, recomputed from the cube")
    # ------------------------------------------------------------------
    # The decisive check for stage 5, and the mirror of check 7.  Check 7
    # proved the BASELINE's objects are W3b's.  This proves the upgrade's
    # objects are the baseline's MORPHOLOGY at a different level -- so a
    # difference in the two gate verdicts is attributable to the threshold
    # policy and to nothing else, which is the only claim stage 5 makes.
    from stereo_butterflai.detect import adaptive, baseline   # noqa: PLC0415
    upg_led = detect_dir() / ".upgrade_done.jsonl"
    if not upg_led.exists():
        say("   (stage 5 has not run)")
    else:
        from _w4_common import work_hash_upgrade              # noqa: PLC0415
        rows = read_ledger(upg_led, work_hash_upgrade())
        say(f"   {len(rows)} frames in the stage-5 ledger")
        cube = store.open_cube(condq_cube_path("parity"))
        band = float(load_config().preregistered.detection["upgrade"]
                     ["stat_band_deg"])
        floors = sorted(load_config().preregistered.min_area_deg2)
        keys = sorted(rows, key=int)
        sample = keys[::max(1, len(keys) // 25)][:25]
        worst_lvl, worst_n, ncmp = 0.0, 0, 0
        for k in sample:
            r = rows[k]
            i = int(r["frame_index"])
            c = cube.contrast.isel(time=i).values.astype("float64")
            if r.get("wedge_finite_masked"):
                continue            # the masked frames need frame_geometry
            lvl = adaptive.adaptive_level(c, 3.0, lat_limit=band)
            worst_lvl = max(worst_lvl, abs(lvl - float(r["level_k3"])))
            # and the objects at that level are the baseline's, exactly
            lab_a, ar_a, _ = adaptive.detect_adaptive(c, 3.0, floors[0],
                                                      lat_limit=band)
            _lab_b, ar_b = baseline.detect(c, float("nan"), floors[0],
                                           absolute=lvl)
            worst_n = max(worst_n, abs(len(ar_a) - len(ar_b)))
            ncmp += 1
        say(f"   {ncmp} frames recomputed from the cube")
        say(f"   worst |level(k=3) - ledger| {worst_lvl:.3e}")
        check("the recorded adaptive level is reproducible from the cube",
              ncmp > 0 and worst_lvl < 1e-9,
              f"worst {worst_lvl:.3e}")
        check("the upgrade's objects ARE the baseline's morphology",
              ncmp > 0 and worst_n == 0,
              f"worst object-count difference {worst_n}")

    # ------------------------------------------------------------------
    say("\n16. stage 5: the clipped statistic cannot have decided anything")
    # ------------------------------------------------------------------
    # The one way stage 5 could become a second bite at a pre-registered
    # criterion: run two statistics, then quote whichever passed.  The
    # promotion verdict is RECOMPUTED here from the gate table's plain rows,
    # against the manifest the pipeline wrote, so agreement is a measurement.
    import json                                               # noqa: PLC0415
    gpath = detect_dir() / "upgrade_gate.parquet"
    rpath = detect_dir() / "upgrade_recovery.parquet"
    mpath = detect_dir() / "upgrade.manifest.json"
    if not (gpath.exists() and rpath.exists() and mpath.exists()):
        say("   (stage 5 has not written its tables)")
    else:
        g = pd.read_parquet(gpath)
        rr = pd.read_parquet(rpath)
        man = json.loads(mpath.read_text())["params"]
        check("every clipped row is marked as not deciding",
              not bool(g[g.policy == "clipped"].decides.any())
              and not bool(rr[rr.policy == "clipped"].decides.any()),
              "the published sigma-clip is a diagnostic (D24)")
        gm = float(load_config().preregistered.gate_max_sigma)
        rmin = float(load_config().preregistered.second_attempt[
            "signal_recovery_min"])
        gp = g[(g.variant == "conditioned_q") & (g.policy == "plain")]
        rp = rr[(rr.variant == "conditioned_q") & (rr.policy == "plain")]
        n_pass = int((gp.sigma_poisson <= gm).sum())
        rec_ok = bool((rp.recovered_vs_raw >= rmin).all())
        want = bool(n_pass >= 5 and rec_ok)
        say(f"   plain policy: gate {n_pass}/{len(gp)} cells, "
            f"recovery worst {rp.recovered_vs_raw.min():.2f} "
            f"against a floor of {rmin}")
        gc = g[(g.variant == "conditioned_q") & (g.policy == "clipped")]
        say(f"   clipped diagnostic, for contrast: gate "
            f"{int((gc.sigma_poisson <= gm).sum())}/{len(gc)} cells")
        check("the promotion verdict follows the pre-registered rule",
              bool(man["promoted"]) == want,
              f"recomputed {want}, manifest {man['promoted']}")
        check("gate_max_sigma was not relaxed for the upgrade",
              float(man["gate_max_sigma"]) == 1.0,
              f"{man['gate_max_sigma']}")

    # ------------------------------------------------------------------
    say("\n17. stage 5 cites the paper the rule is actually in (D24)")
    # ------------------------------------------------------------------
    # A citation defect cannot be caught by any numeric check, and this one
    # survived a plan, a config pre-registration and a CLAUDE.md instruction
    # before a re-read found it.  The guard is cheap: the module that
    # implements the rule must name its real source AND name the paper it is
    # not, because the wrong attribution is the thing that keeps coming back.
    src = (ROOT / "stereo_butterflai" / "detect" / "adaptive.py").read_text()
    check("the adaptive detector names its real source",
          "2609.00225" in src and "Jha" in src,
          "arXiv:2609.00225 section IV.1")
    check("and names the paper it is NOT",
          "Hamada" in src and "D24" in src,
          "Hamada et al. 2024 states no sigma multiplier")

    # ------------------------------------------------------------------
    say("\n18. the promoted detector measures its OWN recall (it is not inherited)")
    # ------------------------------------------------------------------
    # The single most inviting shortcut after a promotion: quote the
    # baseline's completeness curve beside the promoted catalogue's objects.
    # They are different detectors, so they are different curves, and W9's
    # selection function would be wrong by whatever the difference is.  This
    # check fails if the promoted table is missing, if it was written over the
    # baseline's, or if the two tables somehow agree exactly -- which would
    # mean one of them was copied rather than measured.
    kb_a = catalog_dir() / "kmas_benchmark_adaptive_parity.parquet"
    kb_b = catalog_dir() / "kmas_benchmark_parity.parquet"
    if not kb_a.exists():
        say("   the promoted benchmark has not been run")
        check("the promoted catalogue has a recall curve of its own",
              False, "kmas_benchmark_adaptive_parity.parquet is missing")
    else:
        ta, tb = pd.read_parquet(kb_a), pd.read_parquet(kb_b)
        pa = promoted_primary_cell()
        pb_ = primary_cell()
        ra = ta[(ta.rung == float(pa["rung"]))
                & (ta.min_area_deg2 == float(pa["min_area_deg2"]))]
        rb = tb[(tb.rung == float(pb_["rung"]))
                & (tb.min_area_deg2 == float(pb_["min_area_deg2"]))]
        say(f"   promoted primary recall {ra.recovered.mean():.4f} over "
            f"{len(ra)} group-days")
        say(f"   baseline primary recall {rb.recovered.mean():.4f} over "
            f"{len(rb)} group-days")
        check("the promoted catalogue has a recall curve of its own",
              len(ra) > 0, f"{len(ra)} group-days")
        check("it did not overwrite the baseline's",
              kb_a != kb_b and len(rb) > 0,
              "two tables, two filenames, two work hashes")
        check("the two curves are measurements, not a copy",
              abs(float(ra.recovered.mean()) - float(rb.recovered.mean()))
              > 1e-9,
              f"they differ by "
              f"{float(rb.recovered.mean()) - float(ra.recovered.mean()):+.4f}")
        # And it must still select nothing: the promoted primary is named in
        # config, so recall cannot have chosen it.
        man = json.loads((catalog_dir()
                          / "kmas_benchmark_adaptive_parity.manifest.json"
                          ).read_text())
        check("the promoted benchmark still selects nothing",
              man["params"]["match_rule"]["may_select"] is False
              and list(man["params"]["primary_cell"])
              == [float(pa["rung"]), float(pa["min_area_deg2"])],
              "may_select=False, primary cell from config")

    # ------------------------------------------------------------------
    say("\n19. W5's tracking catalogue is a decision, and it did not rewrite one")
    # ------------------------------------------------------------------
    # The PI chose the BASELINE for W5 on completeness, after a gate had
    # promoted the adaptive detector on a systematic.  Both must stay true at
    # once, and the failure mode is that the later choice quietly edits the
    # earlier verdict -- a completeness measurement overturning a gate result,
    # which is decision D4 wearing a different hat.
    trk = cfg.preregistered.tracking
    promo_c = cfg.preregistered.promotion
    if not trk:
        check("W5 has a licensed catalogue to track", False, "unset")
    else:
        cat = tracking_catalogue()
        say(f"   W5 tracks {trk['detector']} "
            f"{trk['rung']} / {trk['min_area_deg2']} deg2 "
            f"({trk['eps_split']}), reason: {trk['reason']}")
        say(f"   file {cat.name}, exists={cat.exists()}")
        check("the tracking catalogue exists on disk", cat.exists(), cat.name)
        check("it names a cell its own detector licensed",
              (float(trk["rung"]), float(trk["min_area_deg2"]))
              in {(float(r), float(a)) for r, a
                  in (cfg.preregistered.detection["licensed_cells"]
                      if trk["detector"] == "baseline"
                      else promo_c["licensed_cells"])},
              "the W3b restriction and the promotion both live in those lists")
        # THE one that matters: the promotion record is untouched.
        check("the promotion verdict is intact",
              promo_c["promoted"] is True
              and promo_c["primary"]["detector"] == "adaptive",
              "promoted=True, adaptive is still the promoted detector")
        check("the tracking choice does not claim to revoke it",
              trk.get("revokes_promotion", False) is False,
              "a completeness choice may not overturn a gate verdict")
        man = json.loads((detect_dir() / "upgrade.manifest.json").read_text())
        check("and stage 5's recorded verdict still reads PROMOTE",
              man["params"]["promoted"] is True
              and man["params"]["gate_cells_passed"] == 6,
              man["params"]["verdict"])
        # The fifth key: re-deciding what W5 tracks must not stale anything
        # that was settled before the choice existed.
        keys = {"detect": work_hash_w4(), "upgrade": work_hash_upgrade(),
                "promoted": work_hash_promoted(), "track": work_hash_track()}
        say("   " + "  ".join(f"{k} {v[:8]}" for k, v in keys.items()))
        check("the tracking key is distinct from all three detection keys",
              len(set(keys.values())) == 4,
              "re-deciding what to track restamps tracks and nothing else")

    say(f"\n{len(OK)} checks passed, {len(BAD)} failed")
    for b in BAD:
        say(f"  FAILED: {b}")
    return 1 if BAD else 0


if __name__ == "__main__":
    raise SystemExit(main())
