#!/usr/bin/env python
"""W2 stage 4: measure the compositor's seams, and the grid's own Carrington.

For a sample of science frames: predict where the winner-takes-all join falls
from the ephemeris, measure where the brightness discontinuity actually falls,
and record the residual and the contrast against a shuffled-longitude control.

WHY THIS IS NOT A NICETY.  The JHU/APL compositor placed every pixel at a
Carrington longitude using ITS OWN ephemeris.  If that convention differs from
sunpy's -- for instance the uniform-rate closed form, whose error is a smooth
annual oscillation of ~1.4 deg amplitude (defect D9) -- then every longitude
in the cube carries an ANNUAL-PERIOD WOBBLE, in exactly the coordinate
Headline B measures, over a baseline of only 3.6 years.  Fitting the residual
against time is the test.  A flat residual retires the risk; an annual one is
a correction W3 must apply.  Either answer is a result, and W3 is the kill
criterion gate, so it must not inherit this unmeasured.

THE CONTROL IS NOT OPTIONAL.  Without it, "we found a gradient at the seam"
and "the Sun has gradients" are the same sentence.

RUNS UNATTENDED; resumable per frame on the geometry section hash.

    python pipelines/measure_seams.py --detach
    python pipelines/measure_seams.py --status
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from stereo_butterflai.config import (GEOMETRY_SECTIONS, load_config,       # noqa: E402
                                      section_hash)
from stereo_butterflai.geometry import seams                                # noqa: E402
from stereo_butterflai.harvest import runner                                # noqa: E402
from stereo_butterflai.io import store, tables                              # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest     # noqa: E402
from stereo_butterflai.runstate import append_ledger, read_ledger           # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_geometry import OBS_KEY, geometry_dir, frames_path, states_for   # noqa: E402

STAGE = "seams"
PREFIX = "w2"
LEDGER = ".seams_done.jsonl"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--n", type=int, default=0, help="override geometry.seam_sample")
    a = ap.parse_args()

    if a.status:
        return runner.print_status(STAGE)
    if a.detach and not runner.is_detached_child():
        runner.detach(STAGE, prefix=PREFIX,
                      status_cmd="python pipelines/measure_seams.py --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    cfg = load_config()
    g = cfg.geometry
    gdir = geometry_dir()
    ghash = section_hash(cfg.raw, GEOMETRY_SECTIONS)
    n_want = a.n or int(g["seam_sample"])
    half = float(g["seam_half_width_deg"])
    lat_limit = float(g["seam_lat_limit"])

    frames = tables.read_table(frames_path(), required=["t_obs", "frame_index", "era"])
    obs = tables.read_table(gdir / "observers.parquet")
    wide = obs.pivot(index="t_obs", columns="observer",
                     values=["carr_lon", "carr_lat", "r_au"])
    wide.columns = [f"{x}_{OBS_KEY[y]}" for x, y in wide.columns]
    wide = wide.reset_index()
    wide["t_obs"] = pd.to_datetime(wide["t_obs"], utc=True)

    frames["t_obs"] = pd.to_datetime(frames["t_obs"], utc=True)
    sci = frames[frames["era"] == "science"].reset_index(drop=True)
    # Clean frames only: a frame missing an observer has no three-way seam set
    # to measure, and the three that do are the subject of the wedge test
    # instead.  Flagged, never silently included.
    flagged = sci.qc_flags.apply(
        lambda f: ("partial_coverage" in list(f)) or ("low_signal_wedge" in list(f)))
    clean = sci[~flagged].reset_index(drop=True)
    pick = clean.iloc[np.linspace(0, len(clean) - 1, min(n_want, len(clean)))
                      .round().astype(int)].drop_duplicates("frame_index")
    print(f"{len(sci)} science frames, {int(flagged.sum())} flagged out, "
          f"sampling {len(pick)}", flush=True)

    cube = store.open_cube(cfg.path("cubes") / "euv304_harvest_0p4.zarr")
    ledger = gdir / LEDGER
    done = read_ledger(ledger, ghash)
    todo = [r for _, r in pick.iterrows() if str(int(r.frame_index)) not in done]
    print(f"{len(done)} already measured, {len(todo)} to do", flush=True)

    rng = np.random.default_rng(20260101)
    if todo:
        with runner.Runner(STAGE, total=len(todo), prefix=PREFIX) as run:
            for k, r in enumerate(todo):
                if run.stopping:
                    break
                i = int(r.frame_index)
                row = wide[wide.t_obs == r.t_obs]
                if row.empty:
                    run.progress(failed=1)
                    continue
                st = states_for(row.iloc[0])
                frame = cube.euv304.isel(time=i).values
                rec: dict = {"ok": True, "path": str(i), "frame_index": i,
                             "t_obs": r.t_obs.isoformat(), "work_hash": ghash}
                for rule in ("mu", "rho"):
                    # The seam is a tilted CURVE, so each latitude row is
                    # shifted onto its own prediction before stacking.  A
                    # column median would smear the tilt across the window and
                    # destroy the thing being measured.
                    curve = seams.seam_curve(st, rule=rule, lat_limit=lat_limit)
                    rec[f"n_seams_{rule}"] = int(curve.shape[1])
                    resid, contrast = [], []
                    for j in range(curve.shape[1]):
                        prof = seams.stacked_seam_profile(
                            frame, curve[:, j], half, lat_limit=lat_limit)
                        m = seams.measure_seam_stacked(prof, half)
                        rec[f"{rule}_pred_{j}"] = float(np.nanmedian(curve[:, j]))
                        rec[f"{rule}_tilt_{j}"] = float(
                            np.nanmax(curve[:, j]) - np.nanmin(curve[:, j]))
                        rec[f"{rule}_resid_{j}"] = m["residual_deg"]
                        rec[f"{rule}_contrast_{j}"] = m["contrast"]
                        if np.isfinite(m["residual_deg"]):
                            resid.append(m["residual_deg"])
                            contrast.append(m["contrast"])
                    rec[f"{rule}_resid_mean"] = float(np.mean(resid)) if resid else np.nan
                    rec[f"{rule}_contrast_mean"] = (float(np.mean(contrast))
                                                   if contrast else np.nan)
                    # The honesty check: the same statistic at longitudes that
                    # are NOT seams.  Without it, "we found a gradient" and
                    # "the Sun has gradients" are the same sentence.
                    flat = seams.seam_profile(frame, lat_limit=lat_limit)
                    con = seams.seam_contrast(
                        flat, np.nanmedian(curve, axis=0), half, rng=rng)
                    rec[f"{rule}_seam_mean"] = con["seam_mean"]
                    rec[f"{rule}_control_mean"] = con["control_mean"]
                    rec[f"{rule}_ratio"] = con["ratio"]
                append_ledger(ledger, rec)
                run.progress(done=1)
                if k % 50 == 0:
                    run.log(f"  frame {i}  mu ratio {rec['mu_ratio']:.3f}  "
                            f"resid {rec['mu_resid_mean']:+.2f} deg")

    rows = list(read_ledger(ledger, ghash).values())
    df = pd.DataFrame(rows).sort_values("frame_index")
    out = gdir / "seams.parquet"
    tables.write_table(df, out, required=["frame_index", "t_obs", "mu_ratio"])
    print(f"{len(df)} frames -> {out}")
    print(f"  seam/control gradient ratio: median {df.mu_ratio.median():.3f}")
    print(f"  stacked seam contrast:       median "
          f"{df.mu_contrast_mean.median():.3f}")
    print(f"  residual (mu rule):          median {df.mu_resid_mean.median():+.3f} deg, "
          f"std {df.mu_resid_mean.std():.3f}")

    man = build_manifest(
        step="W2", inputs=[gdir / "observers.parquet"], outputs=[out],
        params={"geometry_section_hash": ghash, "n_sampled": int(len(df)),
                "seam_half_width_deg": half, "seam_lat_limit": lat_limit,
                "note": "measured-minus-predicted seam longitude; the annual "
                        "term in it tests the compositor's Carrington convention"})
    write_manifest(gdir / "seams.manifest.json", man)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
