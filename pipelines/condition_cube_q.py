#!/usr/bin/env python
"""W4 stage 1: materialise the BRIGHTNESS-DEPENDENT conditioned cubes.

    C = I / ( quiet_sun(t) * epsilon(mu, lat, q) )

WHY THIS STAGE EXISTS.  The conditioned cube W3 left on disk carries the
quiet-Sun epsilon -- ``eps_model: poly3`` -- which is the correction that
FAILED the gate, 18 of 18 cells.  W3b's brightness-dependent epsilon passed it
in 5 of 6, but W3b conditioned on the fly inside ``test_h1_q.py`` and wrote no
cube.  So the field that actually passed the gate does not exist as a product,
and W4 cannot detect on it until it does.

TWO CUBES, NOT ONE (PI decision D2).

``parity``  PRIMARY.  Each frame is conditioned by the model fitted on the
            OTHER half of the Carrington rotations -- an even-rotation frame
            gets the odd-fit model.  This is exactly what the gate scored, so
            it is the only field the gate's verdict licenses.
``all``     Robustness variant, fitted on all 48 rotations.  More data per
            fit, but every frame is conditioned by a model that saw it, so the
            gate result does not strictly transfer to it.

A test asserts each cube is BITWISE what ``quantile_eps.conditioned_frame_q``
returns, and a second pins the parity-vs-all difference, so the two cannot
drift apart unnoticed.

The W3 cube is neither overwritten nor deleted.  It is the field whose failure
is the first half of the story, and the report needs it.

THE THREE ONE-OBSERVER FRAMES are handled exactly as W3 stage 3 handles them:
``geom_0p4.zarr`` was built from the ephemeris alone, so on 2013-03-11,
2011-10-27 and 2012-03-25 its ``mu`` reports a good emission angle across a
third of a map nobody imaged (defects D14, D15).  For those frames the geometry
is recomputed from the observers that were actually there.

Resumable per frame: a hard kill costs one frame.

    python pipelines/condition_cube_q.py --split parity --detach
    python pipelines/condition_cube_q.py --split all    --detach
    python pipelines/condition_cube_q.py --status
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
from stereo_butterflai.harvest import runner                               # noqa: E402
from stereo_butterflai.io import store                                     # noqa: E402
from stereo_butterflai.photometry import condition                         # noqa: E402
from stereo_butterflai.photometry import quantile_eps as qe                # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402
from stereo_butterflai.runstate import append_ledger, read_ledger          # noqa: E402

from _w3_common import (cube_path, frames_path, geometry_cube_path,        # noqa: E402
                        science_frames, work_hash_q)
from _w4_common import (PREFIX, condq_cube_path, detect_dir,               # noqa: E402
                        quantile_model_path_w4)
from condition_cube import observer_wide, states_of                        # noqa: E402

STAGE = "condq"


def ledger_path(split: str) -> Path:
    return detect_dir() / f".condq_{split}_done.jsonl"


def load_models(split: str) -> dict[str, qe.QuantileEfficiency]:
    """The W3b models this run needs, read from disk, never re-fitted.

    ``parity`` needs both halves; ``all`` needs one.  Re-fitting here would be
    a second place for "what epsilon is this" to drift, and the fit is W3b's
    product, not W4's.
    """
    names = ("even", "odd") if split == "parity" else ("all",)
    out = {}
    for n in names:
        m = qe.QuantileEfficiency.read(quantile_model_path_w4(n))
        worst = m.check_monotone()
        if worst > 1e-9:
            raise SystemExit(
                f"model {n} reorders pixels ({worst:.2e}); a conditioning map "
                "that is not monotone would let a dimmer pixel be mapped above "
                "a brighter one, and the detector would be measuring the "
                "correction rather than the Sun")
        print(f"  epsilon {n:5s}  {len(m.quantiles)} quantiles, "
              f"a(eq) {m.a[0, 0]:+.3f} -> {m.a[-1, 0]:+.3f} over q, "
              f"worst reordering {worst:.2e}")
        out[n] = m
    return out


def model_for(models: dict, split: str, rotation: int) -> qe.QuantileEfficiency:
    """The model that conditions this frame.

    For ``parity`` this is the OUT-OF-SAMPLE choice -- an even-rotation frame
    is conditioned by the model fitted on the ODD rotations -- which is the
    rule ``pipelines/test_h1_q.py`` scored the gate under.  Reimplemented here
    rather than imported because importing ``test_h1_q`` would pull in the
    whole gate; a test asserts the two agree on every rotation in the window.
    """
    if split == "all":
        return models["all"]
    return models["odd" if int(rotation) % 2 == 0 else "even"]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--split", choices=("parity", "all"), default="parity",
                    help="parity (primary, out-of-sample) or all (robustness)")
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()

    stage = f"{STAGE}_{a.split}"
    if a.status:
        return runner.print_status(stage)
    if a.detach and not runner.is_detached_child():
        runner.detach(stage, prefix=PREFIX,
                      status_cmd=f"python pipelines/condition_cube_q.py "
                                 f"--split {a.split} --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    cfg = load_config()
    # KEYED ON W3b's OWN HASH, NOT W4's.  This cube is a materialisation of
    # `conditioned_frame_q` and nothing else: it does not read the ladder,
    # the area floors, the KMAS path or anything else in `detect:`.  Keying
    # it on DETECT_SECTIONS would declare it stale every time a later
    # workstream edits a block this stage never looks at -- which is the
    # exact fault hard rule 12 exists to prevent, one level further in.
    whash = work_hash_q()
    print(f"W4 stage 1: conditioning with the brightness-dependent epsilon")
    print(f"  split      {a.split}"
          f"{'  (PRIMARY -- the field the W3b gate scored)' if a.split == 'parity' else '  (robustness variant)'}")
    print(f"  work hash  {whash[:16]}")
    models = load_models(a.split)

    allf = pd.read_parquet(frames_path())
    allf["t_obs"] = pd.to_datetime(allf["t_obs"], utc=True)
    sci = science_frames()
    if a.limit:
        sci = sci.iloc[np.linspace(0, len(sci) - 1, a.limit).round().astype(int)]

    out_path = condq_cube_path(a.split)
    if not out_path.exists():
        store.create_conditioned_cube(
            out_path, allf["t_obs"].to_numpy(),
            eps_model=f"aft_per_quantile/{a.split}", eps_hash=whash)
        print(f"  created {out_path.name} with {len(allf)} frame slots "
              f"(aligned with the data and geometry cubes)")

    cube = store.open_cube(cube_path())
    geom = store.open_cube(geometry_cube_path())
    wide = observer_wide()
    root = store.open_conditioned_root(out_path)       # opened ONCE (W2 s10)

    ledger = ledger_path(a.split)
    done = read_ledger(ledger, whash)
    todo = [r for _, r in sci.iterrows() if str(int(r.frame_index)) not in done]
    print(f"  {len(sci)} science frames, {len(done)} already conditioned, "
          f"{len(todo)} to do", flush=True)

    if todo:
        with runner.Runner(stage, total=len(todo), prefix=PREFIX) as run:
            for k, r in enumerate(todo):
                if run.stopping:
                    break
                i = int(r.frame_index)
                try:
                    frame = cube.euv304.isel(time=i).values
                    cov = cube.coverage.isel(time=i).values
                    info = {"missing": "none"}
                    if bool(r.one_observer):
                        row = wide[wide.t_obs == r.t_obs]
                        if row.empty:
                            raise ValueError("no ephemeris row for a flagged frame")
                        mu, _win, info = condition.frame_geometry(
                            states_of(row.iloc[0]), frame, one_observer=True,
                            rule=cfg.preregistered.winner_rule)
                    else:
                        mu = geom.mu.isel(time=i).values
                    rot = _rotation_of(r)
                    model = model_for(models, a.split, rot)
                    c, extrap = qe.conditioned_frame_q(
                        frame, mu, float(r.quiet_sun), model)
                    store.write_conditioned_frame(out_path, i, c, extrap, cov,
                                                  root=root)
                except Exception as exc:                        # noqa: BLE001
                    run.log(f"  frame {i} FAILED: {exc}")
                    append_ledger(ledger, {"ok": False, "path": str(i),
                                           "frame_index": i, "error": str(exc),
                                           "work_hash": whash})
                    run.progress(failed=1)
                    continue
                append_ledger(ledger, {
                    "ok": True, "path": str(i), "frame_index": i,
                    "t_obs": r.t_obs.isoformat(),
                    "rotation": rot,
                    "eps_split_used": model.split,
                    "missing_observer": info["missing"],
                    "extrap_frac": float(np.mean(extrap)),
                    "median_contrast": float(np.nanmedian(c)),
                    "work_hash": whash})
                run.progress(done=1)
                if k % 200 == 0:
                    run.log(f"  frame {i}  median C {np.nanmedian(c):.4f}  "
                            f"extrapolated {np.mean(extrap) * 100:.2f}%  "
                            f"eps {model.split}")

    rows = pd.DataFrame(list(read_ledger(ledger, whash).values()))
    print(f"\n{len(rows)} frames conditioned -> {out_path}")
    if len(rows):
        print(f"  median contrast across frames: {rows.median_contrast.median():.4f}")
        print(f"  epsilon held flat on {rows.extrap_frac.median() * 100:.2f}% of "
              f"pixels (median frame), max {rows.extrap_frac.max() * 100:.2f}%")
        if a.split == "parity":
            used = rows.groupby("eps_split_used").size().to_dict()
            print(f"  out-of-sample split: {used} "
                  f"(a frame is NEVER conditioned by a model that saw it)")
        fixed = rows[rows.missing_observer != "none"]
        for _, f in fixed.iterrows():
            print(f"  geometry recomputed for {f.t_obs}: dropped {f.missing_observer}")

    models_used = [quantile_model_path_w4(n) for n in
                   (("even", "odd") if a.split == "parity" else ("all",))]
    write_manifest(detect_dir() / f"condq_{a.split}.manifest.json", build_manifest(
        step="W4",
        inputs=[cube_path(), geometry_cube_path(), *models_used],
        outputs=[out_path],
        params={"detect_section_hash": whash, "n_frames": int(len(rows)),
                "eps_model": "aft_per_quantile", "eps_split": a.split,
                "note": "C = I / (quiet_sun(t) * eps(mu, lat, q)).  The parity "
                        "split is the field the W3b gate scored: each frame is "
                        "conditioned by the model fitted on the OTHER half of "
                        "the Carrington rotations.  The W3 quiet-Sun cube is "
                        "left in place; it is the correction that failed."}))
    return 0


def _rotation_of(row) -> int:
    """Carrington rotation of a frame, from its timestamp.

    The frame manifest carries no rotation number, so it is derived through
    ``photometry.clv.carrington_rotation`` -- the SAME function W3b's gate
    used to split the sample.  Imported rather than reimplemented: if the two
    disagreed by one rotation, half the frames would be conditioned by the
    model that saw them and the out-of-sample guarantee would be silently
    void.  ``test_detect.py`` asserts they agree on every frame in the window.
    """
    from stereo_butterflai.photometry.clv import carrington_rotation
    return int(carrington_rotation(row.t_obs))


if __name__ == "__main__":
    raise SystemExit(main())
