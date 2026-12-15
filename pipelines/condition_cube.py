#!/usr/bin/env python
"""W3 stage 3: write the conditioned contrast cube.

    C = I / ( quiet_sun(t) * epsilon(mu, lat) )

The cube shares its time axis with the data and geometry cubes -- all 2928
harvested frames -- so the three align by index with no bookkeeping.  Only
science frames are conditioned; the rest stay NaN, because epsilon was fitted
on the science window and silently extending it to the ramp-in era would be
exactly the kind of unstated extrapolation this stage exists to avoid.

ONE THING THIS STAGE FIXES IN W2'S PRODUCT.  ``geom_0p4.zarr`` was built from
the ephemeris alone, which is right for 2443 science frames and WRONG for
three: on 2013-03-11, 2011-10-27 and 2012-03-25 one observer contributed no
pixels (defects D14, D15), so the stored ``mu`` reports a good emission angle
across a third of a map nobody imaged.  Conditioning those frames against the
stored geometry would divide real data by an epsilon chosen for an observer
that was not there.  For exactly those frames the geometry is recomputed from
the remaining observers, with the absent one identified FROM THE PIXELS by
``geometry.seams.fit_limb_cutoff`` -- the same measurement that named it in W2,
re-run rather than transcribed.

Resumable per frame: a hard kill costs one frame.

    python pipelines/condition_cube.py --detach
    python pipelines/condition_cube.py --status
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
from stereo_butterflai.photometry.efficiency import EfficiencyModel        # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402
from stereo_butterflai.runstate import append_ledger, read_ledger          # noqa: E402

from _w3_common import (PREFIX, conditioned_cube_path, cube_path,          # noqa: E402
                        efficiency_path, frames_path, geometry_cube_path,
                        photometry_dir, science_frames, work_hash)

STAGE = "condition"
LEDGER = ".condition_done.jsonl"
OBSERVERS = ("Earth", "STEREO-A", "STEREO-B")


def observer_wide() -> pd.DataFrame:
    obs = pd.read_parquet(load_config().path("data_root") / "geometry" / "observers.parquet")
    obs["t_obs"] = pd.to_datetime(obs["t_obs"], utc=True)
    w = obs.pivot(index="t_obs", columns="observer",
                  values=["carr_lon", "carr_lat", "r_au"])
    w.columns = [f"{a}|{b}" for a, b in w.columns]
    return w.reset_index()


def states_of(row: pd.Series) -> dict[str, tuple[float, float, float]]:
    return {n: (float(row[f"carr_lon|{n}"]), float(row[f"carr_lat|{n}"]),
                float(row[f"r_au|{n}"])) for n in OBSERVERS}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()

    if a.status:
        return runner.print_status(STAGE)
    if a.detach and not runner.is_detached_child():
        runner.detach(STAGE, prefix=PREFIX,
                      status_cmd="python pipelines/condition_cube.py --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    cfg = load_config()
    whash = work_hash()
    model = EfficiencyModel.read(efficiency_path())
    print(f"epsilon: model={model.model}, {len(model.lat_centres)} latitude bands, "
          f"fit domain mu >= {model.mu_fit_lo.min():.3f}..{model.mu_fit_lo.max():.3f}")

    allf = pd.read_parquet(frames_path())
    allf["t_obs"] = pd.to_datetime(allf["t_obs"], utc=True)
    sci = science_frames()
    if a.limit:
        sci = sci.iloc[np.linspace(0, len(sci) - 1, a.limit).round().astype(int)]

    out_path = conditioned_cube_path()
    if not out_path.exists():
        store.create_conditioned_cube(
            out_path, allf["t_obs"].to_numpy(), eps_model=model.model,
            eps_hash=whash)
        print(f"created {out_path} with {len(allf)} frame slots "
              f"(aligned with the data and geometry cubes)")

    cube = store.open_cube(cube_path())
    geom = store.open_cube(geometry_cube_path())
    wide = observer_wide()
    root = store.open_conditioned_root(out_path)

    ledger = photometry_dir() / LEDGER
    done = read_ledger(ledger, whash)
    todo = [r for _, r in sci.iterrows() if str(int(r.frame_index)) not in done]
    print(f"{len(sci)} science frames, {len(done)} already conditioned, "
          f"{len(todo)} to do", flush=True)

    if todo:
        with runner.Runner(STAGE, total=len(todo), prefix=PREFIX) as run:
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
                    c, extrap = condition.conditioned_frame(
                        frame, mu, float(r.quiet_sun), model)
                    store.write_conditioned_frame(out_path, i, c, extrap, cov, root=root)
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
                    "missing_observer": info["missing"],
                    "extrap_frac": float(np.mean(extrap)),
                    "median_contrast": float(np.nanmedian(c)),
                    "work_hash": whash})
                run.progress(done=1)
                if k % 200 == 0:
                    run.log(f"  frame {i}  median C {np.nanmedian(c):.4f}  "
                            f"extrapolated {np.mean(extrap) * 100:.2f}%")

    rows = pd.DataFrame(list(read_ledger(ledger, whash).values()))
    print(f"\n{len(rows)} frames conditioned -> {out_path}")
    if len(rows):
        print(f"  median contrast across frames: {rows.median_contrast.median():.4f} "
              f"(1.0 is the quiet Sun by construction)")
        print(f"  epsilon held flat on {rows.extrap_frac.median() * 100:.2f}% of pixels "
              f"(median frame), max {rows.extrap_frac.max() * 100:.2f}%")
        fixed = rows[rows.missing_observer != "none"]
        for _, f in fixed.iterrows():
            print(f"  geometry recomputed for {f.t_obs}: dropped {f.missing_observer}")

    write_manifest(photometry_dir() / "conditioned.manifest.json", build_manifest(
        step="W3", inputs=[cube_path(), geometry_cube_path(), efficiency_path()],
        outputs=[out_path],
        params={"photometry_section_hash": whash, "n_frames": int(len(rows)),
                "eps_model": model.model,
                "mu_floor_applied": None,
                "note": "C = I / (quiet_sun(t) * epsilon(mu, lat)); no mu floor "
                        "(a floor is a three-lobed aperture rotating at the "
                        "Carrington rate -- reported as a robustness variant "
                        "only); geometry recomputed on the three one-observer "
                        "frames"}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
