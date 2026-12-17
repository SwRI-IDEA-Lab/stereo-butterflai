#!/usr/bin/env python
"""The W10 figure set, light and dark, into output/figures/w10/.

v01 the denominator D26 could not build  .  v02 THE GATE, and the two
statistics that disagree  .  v03 the three rungs, and which is policy-free  .
v04 defect D35: S3's derived tolerance against the drift it must absorb  .
v05 the qualifier surface  .  v06 the degeneracy retired, both denominators.

Each figure is skipped, with a line saying so, if the stage that produces its
input has not run.  An empty panel would imply a measurement nobody made.

    python pipelines/make_w10_figures.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai import grid                                      # noqa: E402
from stereo_butterflai.viz import w10 as viz                            # noqa: E402

from _w5_common import blinded_path, nodes_path                         # noqa: E402
from _w10_common import (earth_equivalent_path, gate_path,              # noqa: E402
                         headline_set, passages_path, qualifier_ladder,
                         s3_calibration_path, set_tag, survival,
                         survival_path, tracker)


def _read(p: Path, what: str):
    if not Path(p).exists():
        print(f"  skipped {what}: {Path(p).name} not built yet")
        return None
    return pd.read_parquet(p)


def _miss_distribution(sur, head, pol, a0, n0, b0):
    """How far the prediction actually missed, for regions S2 says survived.

    The second panel of v04, and the whole of defect D35: it is measured
    here rather than stored, because it is a diagnostic ABOUT the product
    and not part of it.
    """
    nd = pd.read_parquet(nodes_path())
    nd = nd.loc[nd["set_tag"] == head]
    c = sur.query("set_tag == @head and policy == @pol and "
                  "area_min_deg2 == @a0 and min_nodes_before == @n0 and "
                  "min_blind_days == @b0 and s2_lineage_connectivity")
    tcol = f"track_id_{pol}"
    out = []
    for r in c.itertuples(index=False):
        tr = nd.loc[nd[tcol] == r.track_id]
        w = tr.loc[(tr["pos"] >= r.return_pos_lo)
                   & (tr["pos"] <= r.return_pos_hi)]
        if len(w):
            out.append(abs(float(grid.lon_delta(
                w["lon"].iloc[0], r.lon_predicted_at_return))))
    return np.asarray(out, dtype=float)


def main() -> int:
    sv, trkr = survival(), tracker()
    head = set_tag(headline_set())
    pol = str(trkr["identity_policy"])
    a0, n0, b0 = qualifier_ladder()[0]
    out_dir = ROOT / "output" / "figures" / "w10"
    out_dir.mkdir(parents=True, exist_ok=True)

    print("W10 figures")
    print(f"  headline set  {head}")

    pas = _read(passages_path(), "the denominator")
    gt = _read(gate_path(), "the terminator gate")
    sur = _read(survival_path(), "the survival table")
    cal = _read(s3_calibration_path(), "the S3 calibration")
    eq = _read(earth_equivalent_path(), "the Earth-equivalent arm")

    tol = miss = None
    if sur is not None and len(sur):
        # The HEADLINE set's tolerance, not the table's first row -- the
        # two sets derive different ones (1.25 deg against 1.5), and
        # .iloc[0] silently returns whichever set sorts first.
        tol = float(sur.loc[sur["set_tag"] == head, "s3_tol_lat_deg"].iloc[0])
        miss = _miss_distribution(sur, head, pol, a0, n0, b0)
        print(f"  prediction miss: median {np.median(miss):.2f} deg over "
              f"{len(miss)} survivors (defect D35)")

    w5_mean = None
    if Path(blinded_path()).exists():
        bl = pd.read_parquet(blinded_path())
        w5_mean = float(bl.query("n_far_side_transits > 0")
                          ["n_blinded_ids"].mean())

    made = viz.all_figures(
        out_dir, pas=pas, gt=gt, sur=sur, cal=cal, eq=eq, miss=miss,
        head=head, a0=a0, n0=n0, b0=b0, pol=pol,
        target=float(sv["s3"]["chance_match_target"]), tol=tol,
        max_sigma=float(sv["terminator_gate"]["max_sigma"]),
        w5_mean=w5_mean)
    for p in made:
        print(f"  wrote {p.relative_to(ROOT)}")
    print(f"\n{len(made)} files in {out_dir.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
