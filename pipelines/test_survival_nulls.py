"""W10 stage 4: the two nulls, and the validation of the one that needs it.

NULL 1 -- ABOUT THE TRACKER (S1, S2)
------------------------------------
OUTLINE's prescription for Headline A, verbatim: *show that measured
survival is not an artifact of merge/split policy or threshold, by reporting
it across the threshold ladder*.  So every rung is recomputed on all 18 of
W5's track sets -- the primary cell under four rotation laws, the five
licensed baseline cells, every rung of the gap ladder, and the promoted
detector's six cells.  **A survival rate that moves with the gap horizon is
a statement about ``max_gap_frames``, and is reported as one.**

NULL 2 -- ABOUT CHANCE (S3)
---------------------------
S3 can find a region by coincidence, so the question is how often a
"survivor" is found at a longitude where NOTHING went in.

The null is a **circular shift in Carrington longitude**: every predicted
return longitude is displaced by one common offset.  That keeps the passage
set's own spatial structure -- its latitude distribution, its clustering,
its area distribution -- and destroys only the correspondence with the
objects actually there.  A uniform redraw is reported beside it as the
cruder comparison.  An **empirical p, never a z** (defect D33).

AND THE NULL IS ITSELF VALIDATED
--------------------------------
``check_leakage_null.py`` is the precedent: W6's leakage null was checked on
500 H0 datasets built from the real marginals and came back at 0.0380
against a nominal 0.0500.  The same is done here -- H0 passage sets whose
return positions carry no real correspondence -- because a null that is not
checked is an assumption.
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
from stereo_butterflai.track import survival as V                       # noqa: E402

from _w5_common import edges_path, nodes_path                           # noqa: E402
from _w10_common import (headline_set, l0_and_time, ladder_sets,        # noqa: E402
                         nulls_path, qualifier_ladder, set_tag,
                         survival, survival_path, tracker,
                         wedge_positions, work_hash_survival)


def _empirical_p(obs: float, null: np.ndarray) -> float:
    """``(1 + #{null >= obs}) / (1 + n)`` -- an empirical p, never a z (D33)."""
    null = np.asarray(null, dtype=float)
    null = null[np.isfinite(null)]
    if not null.size:
        return np.nan
    return float((1 + int((null >= obs).sum())) / (1 + null.size))


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n-null", type=int, default=500)
    ap.add_argument("--n-h0", type=int, default=500)
    ap.add_argument("--seed", type=int, default=20261216)
    a = ap.parse_args()

    sv, trkr = survival(), tracker()
    nl = sv["nulls"]
    whash = work_hash_survival()
    policies = (str(trkr["identity_policy"]), str(trkr["identity_alternate"]))
    minfrac = float(trkr["merge_split_min_fraction"])
    maxgap = int(trkr["max_gap_frames"])
    half = float(trkr["near_side_half_angle_deg"])
    law = str(trkr["rotation_law"])
    arange = tuple(sv["s3"]["area_ratio_range"])
    nominal = float(nl["h0_nominal_rate"])
    a0, n0, b0 = qualifier_ladder()[0]
    head = set_tag(headline_set())
    rng = np.random.default_rng(a.seed)

    print("W10 stage 4: the two nulls")
    print(f"  work hash  {whash[:16]}")
    print(f"  chance null  {nl['chance_null']}   empirical p "
          f"(never a z -- D33)")
    print(f"  validated on H0 at nominal {nominal:g}\n")

    frames, l0, t_days = l0_and_time()
    wedge = wedge_positions(frames)
    allnodes = pd.read_parquet(nodes_path())
    alledges = pd.read_parquet(edges_path())
    surv = pd.read_parquet(survival_path())

    # ------------------------------------------------- NULL 2: chance, for S3
    print("  NULL 2 -- S3 against a place where NOTHING went in")
    nd = allnodes.loc[allnodes["set_tag"] == head].reset_index(drop=True)
    rows2 = []
    for pol in policies:
        cell = surv.query("set_tag == @head and policy == @pol and "
                          "area_min_deg2 == @a0 and min_nodes_before == @n0 "
                          "and min_blind_days == @b0").reset_index(drop=True)
        if not len(cell):
            continue
        tlat = float(cell["s3_tol_lat_deg"].iloc[0])
        tlon = float(cell["s3_tol_lon_deg"].iloc[0])
        obs = float(cell["s3_spatial_recurrence"].mean())

        shift, unif = np.empty(a.n_null), np.empty(a.n_null)
        for s in range(a.n_null):
            # CIRCULAR SHIFT: one common offset, so the passage set keeps
            # its own clustering and loses only the correspondence.
            off = rng.uniform(0.0, 360.0)
            c = cell.assign(lon_predicted_at_return=np.mod(
                cell["lon_predicted_at_return"].to_numpy() + off, 360.0))
            shift[s] = V.s3_survived(c, nd, tol_lat_deg=tlat,
                                     tol_lon_deg=tlon,
                                     area_ratio_range=arange).mean()
            u = cell.assign(lon_predicted_at_return=rng.uniform(
                0.0, 360.0, len(cell)))
            unif[s] = V.s3_survived(u, nd, tol_lat_deg=tlat, tol_lon_deg=tlon,
                                    area_ratio_range=arange).mean()
        rows2.append({"set_tag": head, "policy": pol, "statistic": "s3_rate",
                      "observed": obs,
                      "null_shift_mean": float(shift.mean()),
                      "null_shift_p95": float(np.percentile(shift, 95)),
                      "p_empirical_shift": _empirical_p(obs, shift),
                      "null_uniform_mean": float(unif.mean()),
                      "p_empirical_uniform": _empirical_p(obs, unif),
                      "n_null": int(a.n_null), "n_passages": int(len(cell))})
        print(f"    {pol:<17} observed {obs:.4f}   circular-shift null "
              f"{shift.mean():.4f} (p95 {np.percentile(shift,95):.4f})   "
              f"p = {_empirical_p(obs, shift):.4f}")

    # ------------------------------------- is that null a null?  H0 check
    print("\n  Is the chance null a NULL?  H0 passage sets, no correspondence")
    cell = surv.query("set_tag == @head and policy == @policies[0] and "
                      "area_min_deg2 == @a0 and min_nodes_before == @n0 and "
                      "min_blind_days == @b0").reset_index(drop=True)
    tlat = float(cell["s3_tol_lat_deg"].iloc[0])
    tlon = float(cell["s3_tol_lon_deg"].iloc[0])
    rej = 0
    for _ in range(a.n_h0):
        h0 = cell.assign(lon_predicted_at_return=rng.uniform(0., 360., len(cell)))
        o = float(V.s3_survived(h0, nd, tol_lat_deg=tlat, tol_lon_deg=tlon,
                                area_ratio_range=arange).mean())
        nullv = np.empty(60)
        for s in range(60):
            off = rng.uniform(0.0, 360.0)
            c = h0.assign(lon_predicted_at_return=np.mod(
                h0["lon_predicted_at_return"].to_numpy() + off, 360.0))
            nullv[s] = V.s3_survived(c, nd, tol_lat_deg=tlat, tol_lon_deg=tlon,
                                     area_ratio_range=arange).mean()
        rej += int(_empirical_p(o, nullv) <= nominal)
    rate = rej / a.n_h0
    lo = rate - 1.96 * np.sqrt(rate * (1 - rate) / a.n_h0)
    hi = rate + 1.96 * np.sqrt(rate * (1 - rate) / a.n_h0)
    calibrated = bool(lo <= nominal <= hi)
    print(f"    rejects at {rate:.4f} where {nominal:.4f} is nominal, "
          f"95% CI [{max(lo,0):.4f}, {hi:.4f}]   "
          f"{'CALIBRATED' if calibrated else 'NOT CALIBRATED'}")

    # ------------------------------------------- NULL 1: across the ladder
    print("\n  NULL 1 -- the tracker.  Every rung on all 18 of W5's track sets")
    rows1 = []
    for ts in ladder_sets():
        tag = set_tag(ts)
        nn = allnodes.loc[allnodes["set_tag"] == tag].reset_index(drop=True)
        ee = alledges.loc[alledges["set_tag"] == tag].reset_index(drop=True)
        if not len(nn):
            continue
        mask = V.s2_edge_mask(ee, minfrac)
        reach = V.max_reachable_pos(nn, ee, mask)
        for pol in policies:
            cr = P.find_crossings(nn, l0_deg=l0, t_days=t_days, policy=pol,
                                  half_angle_deg=half, law=ts["rotation_law"],
                                  min_blind_days=b0, area_min_deg2=a0,
                                  min_nodes_before=n0, wedge_pos=wedge)
            if not len(cr):
                continue
            s1 = V.s1_survived(cr, nn, pol)
            s2 = V.s2_survived(cr, nn, reach, max_gap_frames=maxgap)
            rows1.append({"set_tag": tag, "policy": pol, "role": ts["role"],
                          "detector": ts["detector"], "rung": ts["rung"],
                          "min_area_deg2": ts["min_area_deg2"],
                          "rotation_law": ts["rotation_law"],
                          "max_gap_frames": ts["max_gap_frames"],
                          "n_passages": int(len(cr)),
                          "s1_rate": float(s1.mean()),
                          "s2_rate": float(s2.mean())})
    lad = pd.DataFrame(rows1)
    for axis, lab in (("rotation_law", "rotation law"),
                      ("max_gap_frames", "gap horizon"),
                      ("min_area_deg2", "area floor")):
        g = lad.loc[lad.policy == policies[0]].groupby(axis)["s2_rate"]
        if g.ngroups > 1:
            print(f"    S2 across the {lab:<14} "
                  + "  ".join(f"{k}:{v:.4f}" for k, v in g.mean().items()))

    out = pd.concat([pd.DataFrame(rows2).assign(null="chance_s3"),
                     lad.assign(null="tracker_ladder")], ignore_index=True)
    out["h0_rejection_rate"] = rate
    out["h0_nominal"] = nominal
    out["h0_calibrated"] = calibrated
    out["work_hash"] = whash
    p = nulls_path()
    out.to_parquet(p, index=False)
    write_manifest(p.with_suffix(".manifest.json"), build_manifest(
        step="W10", inputs=[survival_path(), nodes_path(), edges_path()],
        outputs=[p],
        params={"survival_section_hash": whash, "n_null": int(a.n_null),
                "n_h0": int(a.n_h0), "seed": int(a.seed),
                "h0_rejection_rate": rate, "h0_nominal": nominal,
                "h0_calibrated": calibrated,
                "note": "Null 1 is about the TRACKER (OUTLINE's prescription "
                        "for Headline A); null 2 is about CHANCE and applies "
                        "to S3 alone. Empirical p, never a z (D33). The "
                        "chance null is itself validated on H0 data, as "
                        "check_leakage_null.py validated W6's."}))
    print(f"\n  wrote {p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
