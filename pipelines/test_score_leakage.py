#!/usr/bin/env python
"""W6 stage 5: the three mandatory mitigations, measured.  NOT A GATE.

**The hazard.**  The sunspot-likelihood score can only be TRAINED where KMAS
can see; the near side *is* the Earth-facing hemisphere; and that hemisphere
rotates in Carrington longitude at exactly the Carrington rate -- hazard H1's
period, and the period Headline B targets.  Applying the score everywhere is
extrapolation along a coordinate that rotates at exactly the period under
test.  OUTLINE section 4 W6(c): "As a covariate rather than a cut this is
testable instead of silent -- but it still has to be tested."

**Mitigation 1 -- condition on emission angle to the WINNING observer**,
never on distance from the sub-Earth point.  A far-side object at STEREO-A
disk centre is seen under better geometry than a near-side object at Earth's
limb; OUTLINE calls getting this backwards "the whole failure mode".
Structural: ``crosslink/leakage.py`` accepts no other covariate, and
``verify_w6.py`` parses the source to prove it.

**Mitigation 2 -- validate on near-limb near-side objects**, the only
population observed under far-side-like geometry AND labelled by KMAS, and
report calibration against emission angle.

**Mitigation 3 -- test for leakage explicitly.**  After conditioning on mu,
does the score still depend on (longitude - L0)?  Scored with the SAME
machinery as W3's gate, W4's upgrade and W5's events, so the number is
directly comparable to 0.60% (all detections) and 14.92% (births).

**IT DECIDES NOTHING, and every row says so.**  The pre-registered gate was
stated on detection counts and its verdict is settled; re-scoring a different
quantity against ``gate_max_sigma`` would be a second bite at a pre-registered
criterion (conventions section 9).  This is a selection effect handed to W9,
exactly as W5 handed on the event-longitude table and W4 the sigma threshold's
activity dependence.  ``preregistered.crosslink.leakage.decides`` is validated
false.

    python pipelines/test_score_leakage.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai.crosslink import leakage as LK                   # noqa: E402
from stereo_butterflai.io import tables                                 # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest # noqa: E402

from _w3_common import science_frames                                   # noqa: E402
from _w5_common import set_tag, tracks_path                             # noqa: E402
from _w6_common import (crosslink, leakage_path, leakage_profile_path,  # noqa: E402
                        mu_bins, primary_crosslink_set, score_path,
                        work_hash_crosslink, xl_dir)
from build_tracks import l0_per_position                                # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.parse_args()

    xl = crosslink()
    lk = xl["leakage"]
    whash = work_hash_crosslink()
    n_bins = int(lk["lon_bins"])
    mode = int(lk["mode"])

    frames = science_frames().reset_index(drop=True)[["frame_index", "t_obs"]]
    l0 = l0_per_position(frames)

    scores = pd.read_parquet(score_path())
    tracks = pd.read_parquet(tracks_path())
    tag = set_tag(primary_crosslink_set())

    print("W6 stage 5: does the score leak the observer's geometry?")
    print(f"  work hash  {whash[:16]}")
    print(f"  condition  {lk['condition_on']}   (mitigation 1, structural)")
    print(f"  near limb  mu <= {lk['near_limb_mu_max']}   (mitigation 2)")
    print(f"  profile    {n_bins} observer-frame bins, mode m = {mode} "
          f"(mitigation 3)")
    print("  DECIDES NOTHING -- a selection effect for W9, not a gate")

    rows, prof_rows, nearlimb = [], [], {}
    for pol in sorted(scores["policy"].unique()):
        s = scores.loc[(scores["set_tag"] == tag) & (scores["policy"] == pol)]
        t = tracks.loc[(tracks["set_tag"] == tag) & (tracks["policy"] == pol)]
        if not len(s) or not len(t):
            continue
        # The score table already carries everything this needs, copied
        # from the track table when the features were built.  Merging the
        # track table back in would create suffixed duplicates.
        d = s.dropna(subset=["score", "mu_centroid_mean", "lon_first",
                             "first_pos"])
        if len(d) < n_bins * 2:
            print(f"  {pol}: only {len(d)} usable tracks -- not profiled")
            continue

        # MITIGATION 2.
        nl = LK.near_limb_calibration(d, mu_max=float(lk["near_limb_mu_max"]))
        nearlimb[pol] = nl
        print(f"\n  {pol} -- mitigation 2, near-limb calibration")
        print(f"    near limb (mu <= {nl['mu_max']:.2f})  n={nl.get('near_limb_n', 0):6d}  "
              f"score {nl.get('near_limb_mean_score', float('nan')):.4f}  "
              f"observed {nl.get('near_limb_observed_rate', float('nan')):.4f}  "
              f"gap {nl.get('near_limb_calibration_gap', float('nan')):+.4f}")
        print(f"    disc      (mu >  {nl['mu_max']:.2f})  n={nl.get('disc_n', 0):6d}  "
              f"score {nl.get('disc_mean_score', float('nan')):.4f}  "
              f"observed {nl.get('disc_observed_rate', float('nan')):.4f}  "
              f"gap {nl.get('disc_calibration_gap', float('nan')):+.4f}")
        if "gap_widening_toward_limb" in nl:
            print(f"    widening toward the limb  "
                  f"{nl['gap_widening_toward_limb']:+.4f}")
            print("    A gap that widens toward the limb is a score that will")
            print("    be wrong on the FAR side, because the far side is")
            print("    where the limb-like geometry is.")

        # MITIGATION 3.  Two quantities, and the pair is the point: the RAW
        # score may be three-lobed simply because mu is, which is not
        # leakage; the RESIDUAL after mu conditioning is the question asked.
        pos = d["first_pos"].to_numpy(dtype=int)
        lon = d["lon_first"].to_numpy(dtype=float)
        # W5's OWN Carrington rotation number, carried through the feature
        # build.  A frame-index proxy (`first_frame // 54`) was used first
        # and is wrong at the ends of rotations; the rotation column exists
        # and is the one every other m = 3 in this project was binned by.
        rot = np.nan_to_num(d["rotation_first"].to_numpy(dtype=float),
                            nan=-1).astype(int)
        resid = LK.residualise_on_mu(d["score"].to_numpy(dtype=float),
                                     d["mu_centroid_mean"].to_numpy(dtype=float),
                                     bins=mu_bins())
        # DEFECT D34, and the PI's decision of 2026-12-16.  `frac_m` divides
        # by the profile's OWN level, and residualising moves that level: it
        # subtracts a per-mu-bin MEDIAN from a bounded, heavily skewed score,
        # so the residual's mean is the distribution's mean-minus-median --
        # its skew -- and not a level at all.  The two rows were therefore
        # never on one scale, and `strict`'s published 8.33% -> 14.00% was
        # mostly a 31% fall in the denominator.
        #
        # `frac_m_ref` fixes the denominator at the RAW profile's level, so
        # the pair can be compared and so the residual amplitude is a
        # fraction of the typical score, which is a quantity.  `frac_m` is
        # KEPT beside it verbatim: a measurement is not deleted for being
        # the wrong one to quote, and the W6 report prints both.
        ref_mean: float | None = None
        for name, vals in (("score_raw", d["score"].to_numpy(dtype=float)),
                           ("score_mu_residual", resid)):
            try:
                st, table = LK.leakage_profile(vals, lon, l0[pos], rot,
                                               n_bins=n_bins, mode=mode,
                                               reference_mean=ref_mean)
            except ValueError as exc:
                print(f"    {name}: {exc}")
                continue
            if ref_mean is None:                 # the RAW row sets the scale
                ref_mean = float(st["mean_bin"])
                st["frac_m_ref"] = st["frac_m"]
            rows.append({"quantity": name, "policy": pol, "set_tag": tag,
                         "n": int(len(d)), "frac_m": st["frac_m"],
                         "frac_m_ref": st["frac_m_ref"],
                         "reference_mean": ref_mean,
                         "amp_m": st["amp_m"], "mean_bin": st["mean_bin"],
                         "sigma_shuffle": st["sigma_shuffle"],
                         "p_shuffle": st["p_shuffle"],
                         "null_amp_mean": st["null_amp_mean"],
                         "null_amp_sd": st["null_amp_sd"],
                         "n_rotations": st["n_rotations"],
                         "decides": False})
            table.insert(0, "quantity", name)
            table.insert(1, "policy", pol)
            table.insert(2, "set_tag", tag)
            table["decides"] = False
            prof_rows.append(table)

    if not rows:
        print("\nnothing to profile")
        return 1
    res = pd.DataFrame(rows)
    tables.write_table(res, leakage_path())
    prof = pd.concat(prof_rows, ignore_index=True)
    tables.write_table(prof, leakage_profile_path())

    print("\n  mitigation 3 -- m = {} in OBSERVER-FRAME longitude.".format(mode))
    print("  Significance is a SHUFFLE NULL, not a Poisson floor: this")
    print("  profile's bin value is a mean probability of order 0.1, so the")
    print("  square root of a count is the square root of a probability and")
    print("  means nothing (defect D30).  The null permutes longitudes WITHIN")
    print("  each rotation, so the score distribution and every bin's")
    print("  occupancy survive and only the score-to-longitude pairing breaks.")
    print(f"    {'quantity':20s} {'policy':16s} {'n':>7s} "
          f"{'frac_m_ref':>11s} {'frac_m':>9s} {'sigma':>8s} {'p':>8s}")
    for r in res.itertuples(index=False):
        print(f"    {r.quantity:20s} {r.policy:16s} {r.n:7d} "
              f"{r.frac_m_ref:11.4f} {r.frac_m:9.4f} "
              f"{r.sigma_shuffle:8.2f} {r.p_shuffle:8.4f}")
    print("\n  QUOTE frac_m_ref, NOT frac_m (defect D34).  Both rows of a")
    print("  policy divide frac_m_ref by the RAW profile's level, so the pair")
    print("  is comparable; frac_m divides each row by its own level, and")
    print("  residualising moves that level -- a residual's mean is the")
    print("  score distribution's SKEW, not a profile level.  frac_m is kept")
    print("  because a measurement is not deleted for being the wrong one to")
    print("  quote.  amp_m and sigma_shuffle precede any division and are")
    print("  unaffected by either choice.")
    print("\n  frac_m_ref is on a mean-score denominator.  W5's event table")
    print("  (all detections 0.0060, births 0.1492) is on a mean-COUNT one,")
    print("  so the two are NOT the same quantity and must not be set side")
    print("  by side -- that comparison is withdrawn.")
    print("\n  THIS DECIDES NOTHING (conventions section 9).  It is carried to")
    print("  W9 as a selection effect, and `decides` is False on every row.")

    write_manifest(xl_dir() / "score_leakage_w6.manifest.json",
                   build_manifest(
        step="W6", inputs=[score_path(), tracks_path()],
        outputs=[leakage_path(), leakage_profile_path()],
        params={"crosslink_section_hash": whash,
                "decides": False,
                "condition_on": str(lk["condition_on"]),
                "near_limb_mu_max": float(lk["near_limb_mu_max"]),
                "lon_bins": n_bins, "mode": mode,
                "near_limb_calibration": {k: {kk: float(vv) for kk, vv
                                              in v.items()}
                                          for k, v in nearlimb.items()},
                "note": "OUTLINE section 6(c)'s three mandatory mitigations, "
                        "measured.  NOT A GATE: the pre-registered gate was "
                        "stated on detection counts and is settled; this is a "
                        "selection effect for W9."}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
