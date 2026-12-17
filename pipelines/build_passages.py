"""W10 stage 1: the DENOMINATOR -- every Earth-blind passage a region entered.

THE POINT OF THIS STAGE IS THE COUNT, AND IT IS PRINTED BEFORE ANY OUTCOME.

``preregistered.tracker.survival_definition`` is vacuous (defect D26):
``survived_transit`` reads 1.0000 under both policies because a transit is
DEFINED as a far-side run inside one track.  The numerator was never the
problem -- the denominator counted only the passages where the answer was
already yes.

This stage builds the other denominator.  A crossing here is a fact about **a
longitude and a clock**: the Sun turns, ``L0`` advances, and a Carrington
longitude that was Earth-visible at ``pos`` is Earth-invisible at ``pos + 1``.
That happens whether or not the detector finds anything there, so a region
whose identity is lost exactly at the terminator still enters the
denominator.  No edge is consulted and nothing after the crossing is read --
``preregistered.survival.qualifier.may_use_post_crossing_information`` is
validated false, and ``tests/test_survival.py`` pins it.

**If too few passages qualify at every rung of both ladders, THAT IS THE
FINDING**, and it arrives here, before any rate has been computed.

Detachable, resumable, and it survives a disconnect (hard rule 9).
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai.provenance import build_manifest, write_manifest  # noqa: E402
from stereo_butterflai.track import passages as P                       # noqa: E402

from _w5_common import nodes_path                                       # noqa: E402
from _w10_common import (PREFIX, l0_and_time, measured_sets,            # noqa: E402
                         passages_path, qualifier_ladder, set_tag,
                         survival, tracker, wedge_positions,
                         work_hash_survival)


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sets", default="headline",
                    choices=("headline", "primary"),
                    help="headline = baseline product + promoted primary")
    a = ap.parse_args()

    sv = survival()
    trkr = tracker()
    whash = work_hash_survival()
    half = float(trkr["near_side_half_angle_deg"])
    law = str(trkr["rotation_law"])
    policies = (str(trkr["identity_policy"]), str(trkr["identity_alternate"]))
    tol = float(sv["passage"]["return_tolerance_days"])

    print("W10 stage 1: the DENOMINATOR -- Earth-blind passages ENTERED")
    print(f"  work hash  {whash[:16]}   (TRACK_SECTIONS + survival)")
    print(f"  near side  |lon - L0| <= {half:g} deg, L0 from W2's ephemeris")
    print(f"  law        {law}  (PREDICTION ONLY -- hard rules 7, 15)")
    print(f"  policies   {policies[0]} (primary), {policies[1]}")
    print("\n  A CROSSING IS GEOMETRY, NOT A DETECTION.  A region that is")
    print("  never seen again still enters this denominator -- that is the")
    print("  whole difference from the vacuous statistic (D26).\n")

    frames, l0, t_days = l0_and_time()
    wedge = wedge_positions(frames)
    print(f"  {len(frames)} science-frame positions, "
          f"median cadence {np.median(np.diff(t_days)) * 24:.1f} h")
    print(f"  {len(wedge)} wedge-masked positions (D14/D15), flagged not dropped")

    sets = measured_sets() if a.sets == "headline" else measured_sets()[:1]
    allnodes = pd.read_parquet(nodes_path())
    ladder = qualifier_ladder()

    out = []
    for ts in sets:
        tag = set_tag(ts)
        nd = allnodes.loc[allnodes["set_tag"] == tag]
        if not len(nd):
            print(f"\n  !! no nodes for {tag}; skipped")
            continue
        role = "PRODUCT" if ts.get("primary") else "blending sensitivity"
        print(f"\n  {tag}   [{role}]   {len(nd):,} nodes")
        for pol in policies:
            for (amin, nmin, bmin) in ladder:
                cr = P.find_crossings(
                    nd, l0_deg=l0, t_days=t_days, policy=pol,
                    half_angle_deg=half, law=law,
                    min_blind_days=bmin, return_tolerance_days=tol,
                    area_min_deg2=amin, min_nodes_before=nmin,
                    wedge_pos=wedge)
                cr["area_min_deg2"] = amin
                cr["min_nodes_before"] = nmin
                cr["min_blind_days"] = bmin
                cr["set_tag"] = tag
                cr["policy"] = pol
                out.append(cr)
        pr = out[-len(ladder) * len(policies)]
        print(f"    primary cell ({ladder[0][0]:g} deg2, "
              f"{ladder[0][1]} nodes, {ladder[0][2]:g} d blind): "
              f"{len(pr):,} passages under {policies[0]}")

    if not out:
        raise SystemExit("no track set produced any node: nothing to measure")

    df = pd.concat(out, ignore_index=True)
    # crossing_id must be unique WITHIN a cell, not across the file.
    df["crossing_id"] = (df.groupby(["set_tag", "policy", "area_min_deg2",
                                     "min_nodes_before", "min_blind_days"])
                           .cumcount().astype(np.int64))
    df["work_hash"] = whash

    print("\n  THE DENOMINATOR, by cell (passages ENTERED, failures included)")
    print("  " + "-" * 74)
    piv = (df.groupby(["set_tag", "policy", "area_min_deg2",
                       "min_nodes_before", "min_blind_days"])
             .agg(n_passages=("crossing_id", "size"),
                  n_return_in_series=("returns_within_series", "sum"),
                  median_blind_days=("blind_days", "median"))
             .reset_index())
    for tag, g in piv.groupby("set_tag"):
        print(f"\n  {tag}")
        print(f"    {'policy':<17}{'area':>6}{'nodes':>7}{'blind':>7}"
              f"{'passages':>10}{'returns':>9}{'blind_d':>9}")
        for r in g.itertuples(index=False):
            print(f"    {r.policy:<17}{r.area_min_deg2:>6.0f}"
                  f"{r.min_nodes_before:>7d}{r.min_blind_days:>7.0f}"
                  f"{r.n_passages:>10,}{int(r.n_return_in_series):>9,}"
                  f"{r.median_blind_days:>9.2f}")

    p = passages_path()
    df.to_parquet(p, index=False)
    write_manifest(p.with_suffix(".manifest.json"), build_manifest(
        step="W10", inputs=[nodes_path()], outputs=[p],
        params={"survival_section_hash": whash,
                "n_rows": int(len(df)), "n_cells": int(len(piv)),
                "sets": [set_tag(t) for t in sets],
                "policies": list(policies),
                "near_side_half_angle_deg": half,
                "rotation_law": law,
                "crossing_is_geometry_not_detection": True,
                "qualifier_sees_past_the_crossing": False,
                "note": "THE DENOMINATOR Headline A never had. A crossing "
                        "is a fact about a longitude and a clock, not an "
                        "edge, so a region whose identity is lost AT the "
                        "terminator still enters it -- which is the whole "
                        "difference from survived_transit (defect D26)."}))
    print(f"\n  wrote {p}   ({len(df):,} rows over {len(piv)} cells)")
    print("\n  NO SURVIVAL RATE HAS BEEN COMPUTED.  Stage 3 (the terminator")
    print("  gate) runs next: if deaths are locked to Earth's terminator,")
    print("  no rate here is worth reading.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
