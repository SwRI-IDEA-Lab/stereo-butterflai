"""Cross-check W10 against things W10 did not write.

Same standing as verify_w1..w6: every check recomputes its quantity by a
DIFFERENT path from the one that produced it, or reads a product an earlier
workstream wrote.  A check that re-runs W10's own code against W10's own
output proves only that the code is deterministic.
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
from stereo_butterflai.catalog import survival_schema as SS             # noqa: E402
from stereo_butterflai.config import (CROSSLINK_SECTIONS,               # noqa: E402
                                      SURVIVAL_SECTIONS, TRACK_SECTIONS,
                                      load_config)

from _w5_common import blinded_path, nodes_path, tracks_path            # noqa: E402
from _w10_common import (earth_equivalent_path, gate_path,              # noqa: E402
                         headline_set, l0_and_time, nulls_path,
                         passages_path, qualifier_ladder,
                         s3_calibration_path, set_tag, survival,
                         survival_clean_path, survival_path, tracker,
                         work_hash_survival)

OK: list[str] = []
BAD: list[str] = []
SKIP: list[str] = []

W10_SOURCES = [ROOT / "pipelines" / n for n in (
    "build_passages.py", "measure_survival.py", "test_terminator_gate.py",
    "test_survival_nulls.py", "measure_earth_equivalent.py",
    "_w10_common.py")]
W10_SOURCES += [ROOT / "stereo_butterflai" / "track" / "survival.py",
                ROOT / "stereo_butterflai" / "track" / "passages.py",
                ROOT / "stereo_butterflai" / "catalog" / "survival_schema.py"]


def say(*a) -> None:
    print(" ".join(str(x) for x in a), flush=True)


def check(name: str, cond: bool, detail: str = "") -> None:
    (OK if cond else BAD).append(name)
    say(f"  [{'ok ' if cond else 'FAIL'}] {name}"
        + (f"   {detail}" if detail else ""))


def skip(name: str, why: str) -> None:
    SKIP.append(name)
    say(f"  [--  ] {name}   {why}")


def _read(p):
    return pd.read_parquet(p) if Path(p).exists() else None


def main() -> int:
    cfg = load_config()
    sv, trkr = survival(), tracker()
    half = float(trkr["near_side_half_angle_deg"])
    a0, n0, b0 = qualifier_ladder()[0]
    head = set_tag(headline_set())

    say("\nverify_w10: Headline A, cross-checked against what W10 did not write")
    say(f"  work hash  {work_hash_survival()[:16]}")

    # ---------------------------------------------- 1. the pre-registration
    say("\n-- the pre-registration --")
    import _w3_common, _w4_common, _w6_common
    pub = {"photometry": (_w3_common.work_hash, "ec88fabc"),
           "photometry_q": (_w3_common.work_hash_q, "20df7e1e"),
           "detect": (_w4_common.work_hash_w4, "edf5874a"),
           "upgrade": (_w4_common.work_hash_upgrade, "f277d62c"),
           "promoted": (_w4_common.work_hash_promoted, "e83b7071"),
           "track": (_w4_common.work_hash_track, "e406c120"),
           "crosslink": (_w6_common.work_hash_crosslink, "29a7a838")}
    moved = [k for k, (f, want) in pub.items() if not f().startswith(want)]
    check("registering Headline A moved NO published section hash",
          not moved, f"7 unmoved" if not moved else f"MOVED: {moved}")
    check("SURVIVAL_SECTIONS keys on the TRACKS, not the cross-link",
          SURVIVAL_SECTIONS == TRACK_SECTIONS + ("preregistered.survival",)
          and "preregistered.crosslink" not in SURVIVAL_SECTIONS,
          "W10 reads no KMAS quantity (D23's converse)")
    check("the vacuous statistic is superseded IN PLACE, not edited",
          trkr["survival_definition"]
          == "same_track_id_before_and_after_a_far_side_transit"
          and sv["supersedes"] == "tracker.survival_definition")
    check("the gate threshold was not relaxed",
          float(sv["terminator_gate"]["max_sigma"]) == 3.0
          and sv["gate_verdict"]["threshold_was_relaxed"] is False
          and sv["gate_verdict"]["decided_after_the_gate"] is True,
          "max_sigma 3.0, and the amendment is dated as an amendment")
    check("S3's tolerance is still null in the registration",
          sv["s3"]["tolerance_lat_deg"] is None
          and sv["s3"]["tolerance_lon_deg"] is None,
          "derived into a product, never written back by hand")

    # ---------------------------------------------- 2. no KMAS, anywhere
    say("\n-- W10 reads no sunspot quantity --")
    src = "\n".join(p.read_text() for p in W10_SOURCES if p.exists()).lower()
    banned = [w for w in ("kmas", "sunspot_score", "group_day", "kmas_uid")
              if f"import {w}" in src or f"{w}_path(" in src]
    check("no W10 source imports or reads a KMAS product",
          not banned, f"found {banned}" if banned else
          "the far side is where Headline A lives")

    pas = _read(passages_path())
    sur = _read(survival_path())
    if pas is None or sur is None:
        skip("every product check", "stage 1 or 2 has not been run")
        say(f"\n{len(OK)} checks passed, {len(BAD)} failed, "
            f"{len(SKIP)} not yet runnable")
        return 1 if BAD else 0

    cols = " ".join(sur.columns).lower()
    check("no survival column names a sunspot quantity",
          not any(w in cols for w in ("kmas", "sunspot", "group")))

    # ------------------------------- 3. the crossings, recomputed LAW-FREE
    say("\n-- the denominator, recomputed from W2's ephemeris --")
    frames, l0, t_days = l0_and_time()
    cell = pas.query("set_tag == @head and policy == 'strict' and "
                     "area_min_deg2 == @a0 and min_nodes_before == @n0 and "
                     "min_blind_days == @b0")
    d_at = np.abs(grid.lon_delta(cell.lon.to_numpy(), l0[cell.pos.to_numpy()]))
    d_nx = np.abs(grid.lon_delta(cell.lon.to_numpy(),
                                 l0[cell.pos.to_numpy() + 1]))
    check("every crossing is Earth-visible at its own epoch",
          bool((d_at <= half).all()), f"max |dlon| {d_at.max():.2f} deg")
    check("a law-free recomputation agrees it is gone one step later",
          float((d_nx > half).mean()) > 0.99,
          f"{100 * (d_nx > half).mean():.2f}% -- the rest is the drift term")
    r = cell.query("returns_within_series")
    check("blind_days matches the geometric half-period",
          abs(float(r.blind_days.median()) - 180.0 / 13.166) < 1.5,
          f"median {r.blind_days.median():.2f} d "
          f"against 180/13.166 = {180/13.166:.2f}")
    check("the denominator contains passages that never return",
          bool((~pas["returns_within_series"]).any()),
          f"{int((~pas['returns_within_series']).sum())} rows -- the "
          "failures D26 could not count")
    check("the observational confound is recorded, not hidden",
          "max_cadence_gap_days" in pas.columns
          and "blind_interval_complete" in pas.columns)

    # ---- the denominator is BIGGER than the vacuous statistic's ----
    trk = _read(tracks_path())
    if trk is not None:
        done = trk.query("set_tag == @head and policy == 'strict'")
        n_tr = int(done["n_far_side_transits"].gt(0).sum())
        check("the new denominator exceeds W5's completed transits",
              len(cell) > n_tr,
              f"{len(cell)} qualifying passages against {n_tr} transits "
              "-- the failures are the difference")

    # ------------------------------------------- 4. the rungs, structurally
    say("\n-- the ladder --")
    c = sur.query("set_tag == @head and area_min_deg2 == @a0 and "
                  "min_nodes_before == @n0 and min_blind_days == @b0")
    s1 = c["s1_track_identity"].to_numpy(bool)
    s2 = c["s2_lineage_connectivity"].to_numpy(bool)
    check("S1 implies S2 -- the ladder is ordered where it must be",
          bool((~s1 | s2).all()),
          f"{int((s1 & ~s2).sum())} violations "
          "(same track but not connected is impossible)")
    by = c.groupby("policy")["s2_lineage_connectivity"].mean()
    check("S2 is near policy-free, which is why it is primary",
          float(by.max() - by.min()) < 0.05,
          "  ".join(f"{k}:{v:.4f}" for k, v in by.items()))
    by1 = c.groupby("policy")["s1_track_identity"].mean()
    check("S1 is NOT policy-free -- hazard H3, sized",
          float(by1.max() - by1.min()) > 0.05,
          "  ".join(f"{k}:{v:.4f}" for k, v in by1.items()))
    check("clean is exactly purity == 1",
          bool((c["clean"].to_numpy(bool)
                == (c["purity"].to_numpy(int) == 1)).all()))
    check("the full table keeps its unclean rows",
          bool((~sur["clean"]).any()),
          f"{int((~sur['clean']).sum())} unclean rows kept")
    clean = _read(survival_clean_path())
    check("the clean subset is a SUBSET and not the whole table",
          clean is not None and len(clean) < len(sur),
          f"{len(clean)} of {len(sur)}" if clean is not None else "")

    # the schema refuses what it must
    try:
        SS.validate(sur.assign(survived_transit=True), policies=("strict",),
                    primary_definition="s2_lineage_connectivity",
                    keep_full_table=True)
        ref = False
    except ValueError:
        ref = True
    check("the schema refuses survived_transit on a real table", ref,
          "D26 cannot re-enter through W10's own product")

    # ------------------------------------------------------- 5. the gate
    say("\n-- the gate --")
    gt = _read(gate_path())
    if gt is None:
        skip("the gate checks", "stage 3 has not been run")
    else:
        base = gt.query("set_tag.str.startswith('baseline')", engine="python")
        prom = gt.query("set_tag.str.startswith('adaptive')", engine="python")
        check("the gate's recorded verdict matches the config amendment",
              (not bool(base["passes"].all()))
              and bool(prom["passes"].all())
              and sv["gate_verdict"]["baseline_verdict"] == "fail"
              and sv["gate_verdict"]["promoted_verdict"] == "pass")
        check("the TERMINATOR statistic itself passed on every cell",
              bool((gt["sigma_end_rate_ratio"].abs() <= 3.0).all()),
              f"max |sigma| {gt['sigma_end_rate_ratio'].abs().max():.2f} "
              "-- what failed is the m=3 term, not the terminator")
        check("the mechanism is recorded beside the verdict",
              "mu_death_ratio" in gt.columns
              and float(base["mu_death_ratio"].max())
              > float(prom["mu_death_ratio"].max()),
              f"baseline up to {base['mu_death_ratio'].max():.3f}, "
              f"promoted up to {prom['mu_death_ratio'].max():.3f}")
        check("dropping the wedge frames changes no verdict",
              bool(gt.groupby(["set_tag", "policy"])["passes"].nunique()
                     .eq(1).all()), "D14/D15 are not the cause")

    # ------------------------------------------------- 6. the nulls
    say("\n-- the nulls --")
    nu = _read(nulls_path())
    if nu is None:
        skip("the null checks", "stage 4 has not been run")
    else:
        ch = nu.query("null == 'chance_s3'")
        # The REGISTERED criterion is the empirical p, not a ratio I chose
        # in a verifier.  The first version of this check asserted
        # `observed > 10 x null` and failed at 8.7x -- a number with no
        # procedure behind it, which is what the p-value is for.
        check("S3 beats a place where nothing went in, at the registered p",
              bool((ch["p_empirical_shift"] <= 0.05).all()),
              "  ".join(f"{r.policy}: {r.observed:.4f} vs "
                        f"{r.null_shift_mean:.4f}, p={r.p_empirical_shift:.4f}"
                        for r in ch.itertuples(index=False)))
        check("the chance null is CALIBRATED on H0 data",
              bool(nu["h0_calibrated"].iloc[0]),
              f"rejects {nu['h0_rejection_rate'].iloc[0]:.4f} at nominal "
              f"{nu['h0_nominal'].iloc[0]:g}")
        lad = nu.query("null == 'tracker_ladder'")
        if len(lad):
            g = lad.groupby("max_gap_frames")["s2_rate"].mean()
            check("the gap-horizon sensitivity is REPORTED, not hidden",
                  len(g) > 1,
                  "  ".join(f"{int(k)}:{v:.4f}" for k, v in g.items()))
            r4 = lad.groupby("rotation_law")["s2_rate"].mean()
            check("the rotation law barely moves S2",
                  float(r4.max() - r4.min()) < 0.10,
                  "  ".join(f"{k}:{v:.4f}" for k, v in r4.items()))

    # ------------------------------------------- 7. the Earth-equivalent
    say("\n-- deliverable A2 --")
    eq = _read(earth_equivalent_path())
    bl = _read(blinded_path())
    if eq is None or bl is None:
        skip("the A2 checks", "stage 5 has not been run")
    else:
        mine = float(eq.query("set_tag == @head and policy == 'strict'")
                       ["mean_ids_per_split_region"].iloc[0])
        w5 = bl.query("n_far_side_transits > 0")["n_blinded_ids"].mean()
        check("A2 agrees with W5's blinded control, a DIFFERENT instrument",
              abs(mine - float(w5)) < 0.15,
              f"{mine:.3f} against W5's {float(w5):.3f} "
              "(re-tracked far-side-clipped cube)")
        check("both denominators are reported",
              {"frac_passages_earth_would_split",
               "mean_ids_over_all_tracks"} <= set(eq.columns))
        check("the all-tracks denominator is near 1, as it must be",
              bool((eq["mean_ids_over_all_tracks"] < 1.2).all()),
              "most tracks never leave the near side -- so it may not be "
              "quoted alone")

    # ------------------------------------------------- 8. S3's derivation
    say("\n-- S3's derived tolerance --")
    cal = _read(s3_calibration_path())
    if cal is None:
        skip("the S3 calibration check", "stage 2 has not been run")
    else:
        tol = float(c["s3_tol_lat_deg"].iloc[0])
        row = cal.query("set_tag == @head and tol_lat_deg == @tol")
        check("the deployed tolerance is the one the null licensed",
              len(row) == 1
              and float(row["chance_match_rate"].iloc[0])
              <= float(sv["s3"]["chance_match_target"]),
              f"+/-{tol:g} deg lat, chance "
              f"{float(row['chance_match_rate'].iloc[0]):.4f} <= "
              f"{sv['s3']['chance_match_target']:g}" if len(row) == 1 else "")

    say(f"\n{len(OK)} checks passed, {len(BAD)} failed, "
        f"{len(SKIP)} not yet runnable")
    for b in BAD:
        say(f"  FAILED: {b}")
    for s in SKIP:
        say(f"  pending: {s}")
    return 1 if BAD else 0


if __name__ == "__main__":
    raise SystemExit(main())
