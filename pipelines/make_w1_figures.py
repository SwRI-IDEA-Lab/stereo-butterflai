#!/usr/bin/env python
"""Regenerate the W1 figure set from the W1 products.

Reads the frame manifest, the slot table and the cube written by
``pipelines/ingest_cube.py``.  Nothing is typed in; if a product is missing the
script says which one and stops.

    python pipelines/make_w1_figures.py [--out-dir ...]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from stereo_butterflai import resources                      # noqa: E402
from stereo_butterflai.config import load_config             # noqa: E402
from stereo_butterflai.harvest import cadence                # noqa: E402
from stereo_butterflai.io import store, tables               # noqa: E402
from stereo_butterflai.viz import w1                         # noqa: E402
from stereo_butterflai.viz.style import save_both_modes      # noqa: E402

DEFAULT_OUT = ROOT / "docs" / "results" / "figures" / "w1"
CUBE_NAME = "euv304_harvest_0p4.zarr"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--cube", type=Path, default=None)
    a = ap.parse_args()
    print(resources.budget_line())

    cfg = load_config()
    cube = a.cube or (cfg.path("cubes") / CUBE_NAME)
    man_path = cube.with_suffix(".frames.parquet")
    slot_path = cube.with_suffix(".slots.parquet")
    for p in (cube, man_path, slot_path):
        if not p.exists():
            print(f"missing {p} -- run pipelines/ingest_cube.py first", file=sys.stderr)
            return 2

    man = tables.read_table(man_path).sort_values("frame_index", ignore_index=True)
    slots = tables.read_table(slot_path)
    gaps = cadence.gap_runs(slots)
    ds = store.open_cube(cube)

    written = []
    written += save_both_modes(lambda m: w1.cadence_figure(slots, gaps, m),
                               a.out_dir, "f01_cadence_and_gaps")
    written += save_both_modes(lambda m: w1.quiet_sun_figure(man, m),
                               a.out_dir, "f02_quiet_sun_drift")
    written += save_both_modes(lambda m: w1.coverage_figure(man, m),
                               a.out_dir, "f03_longitude_coverage")
    written += save_both_modes(lambda m: w1.validity_figure(ds, man, m),
                               a.out_dir, "f04_coverage_maps")
    written += save_both_modes(lambda m: w1.qc_figure(man, m),
                               a.out_dir, "f05_qc_summary")

    for p in written:
        try:
            print(f"  wrote {p.relative_to(ROOT)}")
        except ValueError:
            print(f"  wrote {p}")
    print(f"{len(written)} files")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
