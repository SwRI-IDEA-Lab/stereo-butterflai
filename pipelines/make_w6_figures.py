#!/usr/bin/env python
"""The W6 figure set, light and dark, into output/figures/w6/.

k01 the observing-day record and defect D29  .  k02 near-side completeness
against emission angle  .  k03 blending in link space, both detectors  .
k04 the recurrence assertions by policy and purity  .  k05 the score's
calibration against emission angle, with the near-limb band  .  k06 the
leakage test, in W3's gate units and deciding nothing  .  k07 the
emission-angle systematic and the drift profile with it removed.

Each figure is skipped, with a line saying so, if the stage that produces its
input has not run.  An empty panel would imply a measurement nobody made.

    python pipelines/make_w6_figures.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai.crosslink import link as L                       # noqa: E402
from stereo_butterflai.viz import w6 as viz                             # noqa: E402

from _w4_common import catalog_dir                                      # noqa: E402
from _w5_common import set_tag                                          # noqa: E402
from _w6_common import (calibration_path, crosslink,                    # noqa: E402
                        drift_corrected_path, drift_mu_path,
                        leakage_path, leakage_profile_path, links_path,
                        mu_bins, observing_days_path,
                        primary_crosslink_set, recurrence_path,
                        separation_path)


def _read(p: Path, what: str):
    if not p.exists():
        print(f"  skipped {what}: {p.name} not built yet")
        return None
    return pd.read_parquet(p)


def main() -> int:
    xl = crosslink()
    prim = primary_crosslink_set()
    tag = set_tag(prim)
    out_dir = ROOT / "output" / "figures" / "w6"
    out_dir.mkdir(parents=True, exist_ok=True)

    print("W6 figures")
    print(f"  primary track set  {tag}")

    days = _read(observing_days_path(), "the observing-day record")
    links = _read(links_path(), "the cross-link")
    rec = _read(recurrence_path(), "the recurrence table")
    cal = _read(calibration_path(), "the score calibration")
    lk = _read(leakage_path(), "the leakage statistic")
    prof = _read(leakage_profile_path(), "the leakage profile")
    corr = _read(drift_mu_path(), "the mu correction")
    dprof = _read(drift_corrected_path(), "the corrected drift profile")
    sep = _read(separation_path(), "the law separation table")

    recall = published = None
    plinks = None
    if links is not None:
        plinks = links.loc[links["set_tag"] == tag]
        # k01's longitude panel wants the real group-days once, not once per
        # track set: the KMAS side of the table is identical across sets.
        curve = L.recall_by(plinks, by="mu_to_winner", bins=mu_bins())
        iv = curve.pop("bin")
        curve.insert(0, "mu_mid", [float(x.mid) for x in iv])
        recall = curve
        w4b = catalog_dir() / "kmas_benchmark_parity.parquet"
        if w4b.exists():
            b = pd.read_parquet(w4b)
            s = b[(b["rung"] == prim["rung"])
                  & (b["min_area_deg2"] == prim["min_area_deg2"])]
            published = float(s["recovered"].mean())

    made = viz.all_figures(
        out_dir, days=days,
        # k03 wants EVERY detector, so it is passed the whole table; the
        # other panels want the product cell and are given `plinks`.
        links=plinks if plinks is not None else None,
        recall=recall, rec=rec, cal=cal,
        nearlimb=float(xl["leakage"]["near_limb_mu_max"]),
        lk=lk, prof=prof, corr=corr, dprof=dprof, sep=sep,
        published_recall=published)
    # k03 is re-rendered over EVERY detector, replacing the product-cell
    # version all_figures made: the figure's whole point is the comparison.
    if links is not None and len(links):
        from stereo_butterflai.viz.style import save_both_modes
        made = [m for m in made if "k03_blending" not in m.name]
        made += save_both_modes(lambda m: viz.blending_figure(links, mode=m),
                                out_dir, "k03_blending")
    for p in made:
        print(f"  wrote {p.relative_to(ROOT)}")
    print(f"\n{len(made)} files in {out_dir.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
