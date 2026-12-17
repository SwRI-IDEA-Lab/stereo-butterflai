"""W10 stage 5: what an Earth-only catalogue would have recorded instead.

DELIVERABLE A2, and the reason A1 matters to butterflai2.

Greenwich, Debrecen and KMAS mint a **new identifier** for a far-side
survivor, because from Earth there is no way to know the region coming round
the east limb is the one that left by the west.  ButterflAI 2.0 called that
degeneracy structural; the literature has broken it exactly once, at N = 1
(Finley et al. 2025, one nest, Solar Orbiter).

THE STATEMENT IS NOT "EARTH WOULD MINT A NEW ID" -- that is true by
construction, since Earth has no far-side data.  The content is the RATE:
how many real regions an Earth-only record is actually splitting in two over
this window, and how many identifiers the worst cases accumulate.  That
number did not exist before this denominator did.

TWO DENOMINATORS, AND NEITHER MAY BE QUOTED ALONE
-------------------------------------------------
W5's own caution, registered as ``report_both_denominators``.  The rate over
qualifying passages is one statement; the rate over all tracks is another,
and it is 1.018 on the baseline set because most tracks never leave the near
side.  Quoting either alone misrepresents what the identity layer buys.

W5's BLINDED CONTROL IS THE INDEPENDENT CORROBORATION, and it is cited as
W5's: of the 53 baseline tracks that completed a passage, **100% would read
as >= 2 separate regions** from Earth alone, mean 2.09.  That was measured
by re-tracking a far-side-CLIPPED label cube, a different instrument from
this one, so the two agreeing is evidence and not bookkeeping.

D27 sits on that path: a clipped label map breaks ``detect``'s contiguous
numbering, and before it was fixed the blinded control read 25 identities
per region instead of 2.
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

from _w5_common import blinded_path, tracks_path                       # noqa: E402
from _w10_common import (earth_equivalent_path, headline_set,          # noqa: E402
                         qualifier_ladder, set_tag, survival,
                         survival_path, tracker, work_hash_survival)


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.parse_args()

    sv, trkr = survival(), tracker()
    ee = sv["earth_equivalent"]
    if not ee.get("report_both_denominators"):
        raise SystemExit("earth_equivalent.report_both_denominators is "
                         "registered true; config says otherwise")
    whash = work_hash_survival()
    policies = (str(trkr["identity_policy"]), str(trkr["identity_alternate"]))
    prim = str(sv["primary_definition"])
    a0, n0, b0 = qualifier_ladder()[0]
    head = set_tag(headline_set())

    print("W10 stage 5: the Earth-equivalent arm (deliverable A2)")
    print(f"  work hash  {whash[:16]}")
    print(f"  headline   {head}")
    print(f"  primary    {prim}\n")

    surv = pd.read_parquet(survival_path())
    trk = pd.read_parquet(tracks_path())

    rows = []
    for tag in sorted(surv["set_tag"].unique()):
        for pol in policies:
            cell = surv.query("set_tag == @tag and policy == @pol and "
                              "area_min_deg2 == @a0 and "
                              "min_nodes_before == @n0 and "
                              "min_blind_days == @b0")
            if not len(cell):
                continue
            surv_mask = cell[prim].to_numpy(dtype=bool)
            n_pass = int(len(cell))
            n_surv = int(surv_mask.sum())

            # How many identifiers does Earth mint for ONE physical region?
            # One per Earth-visible episode: a region that survives k
            # passages is seen as k + 1 separate regions.
            per_track = (cell.loc[surv_mask]
                             .groupby("track_id").size().to_numpy())
            mult = per_track + 1 if per_track.size else np.array([])

            # DENOMINATOR 2: all tracks in this set under this policy.
            tt = trk.query("set_tag == @tag and policy == @pol")
            n_tracks = int(len(tt))

            rows.append({
                "set_tag": tag, "policy": pol, "definition": prim,
                "n_passages": n_pass, "n_survived": n_surv,
                "frac_passages_earth_would_split": n_surv / n_pass if n_pass else np.nan,
                "n_regions_earth_would_split": int(per_track.size),
                "mean_ids_per_split_region": float(mult.mean()) if mult.size else np.nan,
                "max_ids_per_split_region": int(mult.max()) if mult.size else 0,
                # DENOMINATOR 2, and it must travel with denominator 1.
                "n_tracks_all": n_tracks,
                "mean_ids_over_all_tracks": (
                    (n_tracks - per_track.size + mult.sum()) / n_tracks
                    if n_tracks else np.nan),
            })

    res = pd.DataFrame(rows)
    print("  HOW MANY REAL REGIONS AN EARTH-ONLY RECORD SPLITS IN TWO")
    print("  " + "-" * 76)
    print(f"  {'set':<34}{'policy':<17}{'pass':>6}{'split':>7}{'frac':>8}"
          f"{'ids/reg':>9}{'max':>5}")
    for r in res.itertuples(index=False):
        mark = " <<" if r.set_tag == head else ""
        print(f"  {r.set_tag:<34}{r.policy:<17}{r.n_passages:>6}"
              f"{r.n_survived:>7}{r.frac_passages_earth_would_split:>8.4f}"
              f"{r.mean_ids_per_split_region:>9.3f}"
              f"{r.max_ids_per_split_region:>5}{mark}")

    print("\n  DENOMINATOR 2 -- over ALL tracks, and it may not be dropped.")
    print("  Most tracks never leave the near side, so this is near 1 by")
    print("  construction; it is the honest scale of the effect and the")
    print("  passage rate above is the honest size of it.")
    for r in res.itertuples(index=False):
        print(f"    {r.set_tag:<34}{r.policy:<17}"
              f"{r.n_tracks_all:>7,} tracks   "
              f"mean ids/track {r.mean_ids_over_all_tracks:.4f}")

    # ---- W5's blinded control, cited as W5's -------------------------
    bl = pd.read_parquet(blinded_path())
    print("\n  W5's BLINDED CONTROL (a DIFFERENT instrument: a re-track of a")
    print("  far-side-clipped label cube), cited as W5's:")
    for tag, g in bl.groupby("set_tag"):
        done = g.loc[g["n_far_side_transits"] > 0]
        print(f"    {tag}: {len(done)} completed passages, "
              f"{100 * (done['n_blinded_ids'] >= 2).mean():.1f}% would read "
              f"as >= 2 regions, mean {done['n_blinded_ids'].mean():.2f}; "
              f"over all {len(g):,} tracks mean "
              f"{g['n_blinded_ids'].mean():.3f}")
    print("\n  NOT RE-RUN ON THE PROMOTED SET.  W5 built the blinded cube for")
    print("  the baseline only, so the corroboration above is a BASELINE")
    print("  number beside a promoted headline, and is labelled as one.")

    res["work_hash"] = whash
    p = earth_equivalent_path()
    res.to_parquet(p, index=False)
    write_manifest(p.with_suffix(".manifest.json"), build_manifest(
        step="W10", inputs=[survival_path(), tracks_path(), blinded_path()],
        outputs=[p],
        params={"survival_section_hash": whash, "definition": prim,
                "headline_set": head,
                "blinded_control_rerun_on_promoted": False,
                "note": "A2 retires the degeneracy ButterflAI 2.0 called "
                        "structural. BOTH denominators are reported and "
                        "neither may be quoted alone (W5's caution). W5's "
                        "blinded control is cited as W5's and is a BASELINE "
                        "number beside a promoted headline."}))
    print(f"\n  wrote {p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
