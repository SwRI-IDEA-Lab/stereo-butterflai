"""W10 stage 2: the three survival rungs, on the denominator stage 1 built.

RUNS AFTER THE GATE, NEVER BEFORE.  If deaths are locked to Earth's
terminator then no rate here is interpretable, which is why
``test_terminator_gate.py`` is stage 3 and runs second.  It did fail on the
baseline set; ``preregistered.survival.gate_verdict`` records the PI's
decision on that, and :func:`_w10_common.headline_set` reads it.

THE LADDER, AND WHY ALL THREE
-----------------------------
    S1  track identity        same ``track_id``                  lower bound
    S2  lineage connectivity  reachable over real merges/splits  PRIMARY
    S3  spatial recurrence    an object in that PLACE            upper bound

S1 against S2 is the result's exposure to hazard H3; S3 against S2 is its
exposure to chance.  A headline with no bound on either side is not one, and
``survival_schema.validate`` refuses a table missing any of them.

S3's TOLERANCE IS DERIVED, NOT CHOSEN
-------------------------------------
It is set at the width where a place-matched null -- the same S3 rule asked
at a longitude where NOTHING went in -- gives a chance-match rate of
``preregistered.survival.s3.chance_match_target``.  Config keeps
``tolerance_lat_deg`` and ``tolerance_lon_deg`` null and ``_validate``
refuses a hand-set value, so the number lives in a product with a manifest
rather than in the registration it was derived under.

PURITY TRAVELS WITH THE HEADLINE
--------------------------------
S2 can be satisfied by a complex that carried six regions round the back and
came back as one object.  Purity counts those identities, is a COLUMN and
never a cut, and ``clean`` (purity == 1) was named before the run.
**Count passages, not rows.**
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai import grid                                      # noqa: E402
from stereo_butterflai.catalog import survival_schema as SS             # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest  # noqa: E402
from stereo_butterflai.track import survival as V                       # noqa: E402

from _w5_common import edges_path, nodes_path                           # noqa: E402
from _w10_common import (headline_set, measured_sets, passages_path,    # noqa: E402
                         qualifier_ladder,
                         s3_calibration_path, set_tag, survival,
                         survival_clean_path, survival_path, tracker,
                         work_hash_survival)

#: The 1-D family the S3 tolerance is searched over.  EUV plage is wider in
#: longitude than in latitude, so the two are tied rather than searched
#: independently: a 2-D scan would be two free parameters where the null can
#: only pin one number.
TOL_SCALE_LON = 2.0
TOL_GRID = np.arange(0.5, 12.01, 0.25)


def _derive_s3_tolerance(cr: pd.DataFrame, nodes: pd.DataFrame, *,
                         target: float, rng, n_draw: int = 20
                         ) -> tuple[float, float, pd.DataFrame]:
    """The width at which S3 matches a place where NOTHING went in, at ``target``.

    Control longitudes are drawn uniformly, matched on the passage's own
    latitude and area -- so the control differs from the signal in exactly
    one respect, which is whether a region actually went round the back to
    that place.
    """
    rows = []
    ctrl = pd.concat([cr.assign(
        lon_predicted_at_return=rng.uniform(0.0, 360.0, len(cr)))
        for _ in range(n_draw)], ignore_index=True)
    for tol in TOL_GRID:
        rate = float(V.s3_survived(ctrl, nodes, tol_lat_deg=float(tol),
                                   tol_lon_deg=float(tol) * TOL_SCALE_LON).mean())
        rows.append({"tol_lat_deg": float(tol),
                     "tol_lon_deg": float(tol) * TOL_SCALE_LON,
                     "chance_match_rate": rate})
    tab = pd.DataFrame(rows)
    ok = tab.loc[tab["chance_match_rate"] <= float(target)]
    if not len(ok):
        raise SystemExit(
            "no tolerance on the grid reaches the registered chance-match "
            f"target {target}: the loosest is "
            f"{tab['chance_match_rate'].min():.4f}.  That is a finding about "
            "object density, not a reason to raise the target.")
    best = ok.iloc[-1]          # the WIDEST tolerance still inside the target
    return float(best.tol_lat_deg), float(best.tol_lon_deg), tab


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--seed", type=int, default=20261216)
    a = ap.parse_args()

    sv, trkr = survival(), tracker()
    whash = work_hash_survival()
    policies = (str(trkr["identity_policy"]), str(trkr["identity_alternate"]))
    minfrac = float(trkr["merge_split_min_fraction"])
    maxgap = int(trkr["max_gap_frames"])
    target = float(sv["s3"]["chance_match_target"])
    arange = tuple(sv["s3"]["area_ratio_range"])
    head = set_tag(headline_set())
    rng = np.random.default_rng(a.seed)

    print("W10 stage 2: the three survival rungs")
    print(f"  work hash  {whash[:16]}")
    print(f"  primary    {sv['primary_definition']}")
    print(f"  headline   {head}   (gate_verdict: "
          f"{sv['gate_verdict']['headline_set']})")
    print(f"  S2 edges   max(frac_parent, frac_child) >= {minfrac:g}"
          f"   (tracker.merge_split_min_fraction, inherited)")

    pas = pd.read_parquet(passages_path())
    allnodes = pd.read_parquet(nodes_path())
    alledges = pd.read_parquet(edges_path())

    out, calib = [], []
    for ts in measured_sets():
        tag = set_tag(ts)
        nd = allnodes.loc[allnodes["set_tag"] == tag].reset_index(drop=True)
        ed = alledges.loc[alledges["set_tag"] == tag].reset_index(drop=True)
        if not len(nd):
            continue
        mask = V.s2_edge_mask(ed, minfrac)
        reach = V.max_reachable_pos(nd, ed, mask)
        print(f"\n  {tag}:  {len(nd):,} nodes, "
              f"{int(mask.sum()):,} of {len(ed):,} edges carry S2")

        # S3's tolerance is derived ON THE PRIMARY CELL of this set, from
        # the control alone, before any S3 rate is read.
        prim = pas.query("set_tag == @tag and policy == @policies[0]")
        cells = prim[["area_min_deg2", "min_nodes_before",
                      "min_blind_days"]].drop_duplicates()
        c0 = cells.iloc[0]
        base = prim.query("area_min_deg2 == @c0.area_min_deg2 and "
                          "min_nodes_before == @c0.min_nodes_before and "
                          "min_blind_days == @c0.min_blind_days")
        tlat, tlon, tab = _derive_s3_tolerance(base, nd, target=target,
                                               rng=rng)
        tab["set_tag"] = tag
        calib.append(tab)
        print(f"    S3 tolerance DERIVED: +/-{tlat:g} deg lat, "
              f"+/-{tlon:g} deg lon  (chance match <= {target:g})")

        for pol in policies:
            sub = pas.loc[(pas.set_tag == tag) & (pas.policy == pol)]
            for key, cr in sub.groupby(["area_min_deg2", "min_nodes_before",
                                        "min_blind_days"], sort=True):
                cr = cr.reset_index(drop=True)
                s1 = V.s1_survived(cr, nd, pol)
                s2 = V.s2_survived(cr, nd, reach, max_gap_frames=maxgap)
                s3 = V.s3_survived(cr, nd, tol_lat_deg=tlat, tol_lon_deg=tlon,
                                   area_ratio_range=arange)
                pur = V.passage_purity(cr, nd, ed, mask)
                row = cr.copy()
                row["s1_track_identity"] = s1
                row["s2_lineage_connectivity"] = s2
                row["s3_spatial_recurrence"] = s3
                row["purity"] = pur["purity"].to_numpy()
                row["purity_saturated"] = pur["purity_saturated"].to_numpy()
                row["clean"] = row["purity"] == 1
                row["s3_tol_lat_deg"] = tlat
                row["s3_tol_lon_deg"] = tlon
                out.append(row)

    df = pd.concat(out, ignore_index=True)
    df["work_hash"] = whash
    SS.validate(df, policies=policies,
                primary_definition=str(sv["primary_definition"]),
                keep_full_table=bool(sv["keep_full_table"]))

    # ---------------------------------------------------------- the result
    prim_def = str(sv["primary_definition"])
    print("\n  SURVIVAL, at the PRIMARY qualifier cell.  Count PASSAGES.")
    print("  " + "-" * 76)
    print(f"  {'set':<34}{'policy':<17}{'n':>6}{'S1':>8}{'S2*':>8}{'S3':>8}"
          f"{'clean':>7}")
    # The REGISTERED primary cell, from qualifier_ladder()[0] -- never the
    # table's first row, which after a sort is the loosest rung and not the
    # one the pre-registration names.
    a0, n0, b0 = qualifier_ladder()[0]
    cell = df.loc[(df.area_min_deg2 == a0) & (df.min_nodes_before == n0)
                  & (df.min_blind_days == b0)]
    print(f"  (primary cell: area >= {a0:g} deg2, >= {n0} nodes before, "
          f">= {b0:g} d blind)")
    for (tag, pol), g in cell.groupby(["set_tag", "policy"]):
        mark = " <<" if tag == head else ""
        print(f"  {tag:<34}{pol:<17}{len(g):>6}"
              f"{g.s1_track_identity.mean():>8.4f}"
              f"{g.s2_lineage_connectivity.mean():>8.4f}"
              f"{g.s3_spatial_recurrence.mean():>8.4f}"
              f"{g.clean.mean():>7.3f}{mark}")
    print(f"\n  * S2 ({prim_def}) is the PRIMARY rung; S1 and S3 bound it.")

    print("\n  PURITY, on the headline set -- S2's guard, and a COLUMN.")
    hp = cell.loc[cell.set_tag == head]
    for pol, g in hp.groupby("policy"):
        vc = g["purity"].value_counts().sort_index()
        print(f"    {pol:<17} " + "  ".join(f"{int(k)}:{int(v)}"
                                            for k, v in vc.items())
              + f"   saturated {int(g.purity_saturated.sum())}")
        s2c = g.loc[g.clean, "s2_lineage_connectivity"]
        print(f"    {'':<17} S2 on clean only: {s2c.mean():.4f} "
              f"on {len(s2c)} passages")

    print("\n  THE QUALIFIER SURFACE, headline set, primary policy")
    hs = df.loc[(df.set_tag == head) & (df.policy == policies[0])]
    print(f"    {'area':>6}{'nodes':>7}{'blind':>7}{'n':>7}"
          f"{'S1':>8}{'S2':>8}{'S3':>8}")
    for key, g in hs.groupby(["area_min_deg2", "min_nodes_before",
                              "min_blind_days"], sort=True):
        print(f"    {key[0]:>6.0f}{key[1]:>7d}{key[2]:>7.0f}{len(g):>7}"
              f"{g.s1_track_identity.mean():>8.4f}"
              f"{g.s2_lineage_connectivity.mean():>8.4f}"
              f"{g.s3_spatial_recurrence.mean():>8.4f}")

    p = survival_path()
    df.to_parquet(p, index=False)
    df.loc[df["clean"]].to_parquet(survival_clean_path(), index=False)
    pd.concat(calib, ignore_index=True).to_parquet(s3_calibration_path(),
                                                   index=False)
    write_manifest(p.with_suffix(".manifest.json"), build_manifest(
        step="W10", inputs=[passages_path(), nodes_path(), edges_path()],
        outputs=[p, survival_clean_path(), s3_calibration_path()],
        params={"survival_section_hash": whash, "n_rows": int(len(df)),
                "primary_definition": prim_def, "headline_set": head,
                "s2_min_fraction": minfrac,
                "s3_chance_match_target": target,
                "policies": list(policies),
                "note": "Three rungs on every row. S1 bounds S2 below and "
                        "S3 bounds it above; purity is a column and never a "
                        "cut. COUNT PASSAGES, NOT ROWS -- the table holds "
                        "every qualifier rung and both policies."}))
    print(f"\n  wrote {p}  ({len(df):,} rows)")
    print("  NO NULL HAS BEEN RUN YET: stage 4 turns S3 into a rate and")
    print("  validates its null on H0 data before anything is quoted.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
