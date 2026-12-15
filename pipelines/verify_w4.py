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

from _w3_common import (cube_path, geometry_cube_path, science_frames)     # noqa: E402
from _w4_common import (all_cells, condq_cube_path, detect_dir,            # noqa: E402
                        excluded_cells, licensed_cells, primary_cell,
                        quantile_model_path_w4, work_hash_w4)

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
        done = read_ledger(led, whash)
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
    if not led.exists():
        say("  (the parity cube does not exist yet)")
    else:
        rows = pd.DataFrame(list(read_ledger(led, whash).values()))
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

    say(f"\n{len(OK)} checks passed, {len(BAD)} failed")
    for b in BAD:
        say(f"  FAILED: {b}")
    return 1 if BAD else 0


if __name__ == "__main__":
    raise SystemExit(main())
