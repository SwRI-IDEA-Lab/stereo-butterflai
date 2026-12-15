#!/usr/bin/env python
"""The W3 figure set, each rendered light and dark.

    python pipelines/make_w3_figures.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai import grid                               # noqa: E402
from stereo_butterflai.config import load_config                 # noqa: E402
from stereo_butterflai.io import store, tables                   # noqa: E402
from stereo_butterflai.photometry.efficiency import EfficiencyModel  # noqa: E402
from stereo_butterflai.viz import w3 as figs                     # noqa: E402

from _w3_common import (conditioned_cube_path, cube_path,        # noqa: E402
                        efficiency_path, geometry_cube_path,
                        photometry_dir, science_frames, stack_path)


def _opt(p: Path):
    return tables.read_table(p) if p.exists() else None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=ROOT / "docs/results/figures/w3")
    a = ap.parse_args()
    cfg = load_config()
    a.out.mkdir(parents=True, exist_ok=True)

    stack = tables.read_table(stack_path())
    model = EfficiencyModel.read(efficiency_path())
    per_obs = _opt(photometry_dir() / "efficiency_per_observer.parquet")
    bright = _opt(photometry_dir() / "h1_brightness.parquet")
    bright_clv = _opt(photometry_dir() / "clv_by_percentile.parquet")
    gatetab = _opt(photometry_dir() / "h1_gate.parquet")

    obs = tables.read_table(cfg.path("data_root") / "geometry" / "observers.parquet")
    obs["t_obs"] = pd.to_datetime(obs["t_obs"], utc=True)

    frames = None
    cp = conditioned_cube_path()
    if cp.exists():
        sci = science_frames()
        # A frame near the middle of the window, where the three observers are
        # closest to equilateral and the seams are most symmetric.
        i = int(sci.iloc[len(sci) // 2].frame_index)
        raw = store.open_cube(cube_path()).euv304.isel(time=i).values
        con = store.open_cube(cp).contrast.isel(time=i).values
        mu = store.open_cube(geometry_cube_path()).mu.isel(time=i).values
        t_obs = sci.iloc[len(sci) // 2].t_obs
        o = obs[obs.t_obs == t_obs]
        sub = {r.observer: float(r.carr_lon) for _, r in o.iterrows()}
        frames = (raw, con, mu, sub)

    # f02 needs the per-frame curves themselves -- a spread of 40 frames
    # across the window, read back from the stage-1 shards.
    sh = sorted((photometry_dir() / "clv_shards").glob("*.parquet"))
    shards = [tables.read_table(x) for x in sh[::max(1, len(sh) // 40)]] if sh else []

    # f06's right-hand panel: detected objects against longitude measured
    # from the sub-Earth point, stacked over every rotation, at the ladder's
    # loosest rung and smallest area floor -- where the systematic is largest.
    gate_profiles = {}
    obj = sorted((photometry_dir() / "h1_shards").glob("obj_*.parquet"))
    if obj:
        d = pd.concat([tables.read_table(x) for x in obj], ignore_index=True)
        d = d[(d.area_deg2 >= 4) & (d.rung == 1.6)]
        nb = int(cfg.photometry["gate_lon_bins"])
        for v in ("raw", "conditioned"):
            s_ = d[d.variant == v]
            if not len(s_):
                continue
            rel = grid.lon_delta(s_.lon.to_numpy(), s_.l0.to_numpy()) % 360.0
            h, _ = np.histogram(rel, bins=nb, range=(0, 360))
            gate_profiles[v] = h / h.mean()

    made = figs.all_figures(stack, model, per_obs, obs, bright, gatetab,
                            frames, shards, gate_profiles, bright_clv,
                            cfg, a.out)
    for m in made:
        print(f"  {m}")
    print(f"{len(made)} files -> {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
