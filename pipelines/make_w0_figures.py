#!/usr/bin/env python
"""Regenerate the W0 figure set from committed fixtures.

Every figure is built from a committed fixture or a measured quantity; nothing
is typed in.  f07 additionally needs one NATIVE frame, which is 26 MB and is
therefore not committed -- pass --native to include it, or the script writes the
other six and says so.

    python pipelines/make_w0_figures.py [--native DIR] [--out-dir ...]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai import resources                      # noqa: E402
from stereo_butterflai.viz import w0                         # noqa: E402
from stereo_butterflai.viz.style import save_both_modes      # noqa: E402

FIXTURES = ROOT / "tests" / "fixtures"
DEFAULT_OUT = ROOT / "docs" / "results" / "figures" / "w0"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--native", type=Path, default=None,
                    help="directory holding a native *_304.fts for f07")
    a = ap.parse_args()
    print(resources.budget_line())

    from make_fixtures import build, m3_field, sub_observer_lons
    frames, truth, _ = build()
    z = np.load(FIXTURES / "real" / "frames_1deg.npz", allow_pickle=False)
    meta = json.loads((FIXTURES / "real" / "frames_1deg.json").read_text())
    kmas = pd.read_csv(FIXTURES / "kmas_2012.csv")

    written = []
    written += save_both_modes(lambda m: w0.real_map_figure(z, meta, m),
                               a.out_dir, "f01_science_window")
    written += save_both_modes(lambda m: w0.hazard_h1_figure(m3_field, sub_observer_lons, m),
                               a.out_dir, "f02_hazard_h1_m3")
    written += save_both_modes(lambda m: w0.hazard_h2_figure(frames, m),
                               a.out_dir, "f03_hazard_h2_threshold")
    written += save_both_modes(lambda m: w0.seam_figure(frames, m),
                               a.out_dir, "f04_seam_morphology")
    written += save_both_modes(lambda m: w0.fixture_figure(frames, truth, m),
                               a.out_dir, "f05_synthetic_fixture")
    written += save_both_modes(lambda m: w0.defects_figure(kmas, m),
                               a.out_dir, "f06_defects_d9_d6")

    if a.native:
        from stereo_butterflai.io.fits_map import read_native
        src = sorted(Path(a.native).glob("*_304.fts"))
        if src:
            native, _ = read_native(src[0])
            written += save_both_modes(lambda m: w0.resolution_figure(native, m),
                                       a.out_dir, "f07_resolution")
        else:
            print(f"  skipping f07: no *_304.fts in {a.native}")
    else:
        print("  skipping f07: pass --native DIR with one native frame (26 MB, uncommitted)")

    for p in written:
        print(f"  wrote {p.relative_to(ROOT)}")
    print(f"{len(written)} files")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
