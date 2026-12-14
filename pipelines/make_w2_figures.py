#!/usr/bin/env python
"""The W2 figure set: f01-f06, each rendered light and dark.

    python pipelines/make_w2_figures.py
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

from stereo_butterflai.config import load_config          # noqa: E402
from stereo_butterflai.io import tables                   # noqa: E402
from stereo_butterflai.viz import w2 as figs              # noqa: E402
from build_geometry import geometry_dir                   # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=ROOT / "docs/results/figures/w2")
    a = ap.parse_args()

    cfg = load_config()
    gdir = geometry_dir()
    a.out.mkdir(parents=True, exist_ok=True)

    obs = tables.read_table(gdir / "observers.parquet")
    obs["t_obs"] = pd.to_datetime(obs["t_obs"], utc=True)
    seam = None
    p = gdir / "seams.parquet"
    if p.exists():
        seam = tables.read_table(p)
        seam["t_obs"] = pd.to_datetime(seam["t_obs"], utc=True)

    made = figs.all_figures(obs, seam, a.out)
    for m in made:
        print(f"  {m}")
    print(f"{len(made)} files -> {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
