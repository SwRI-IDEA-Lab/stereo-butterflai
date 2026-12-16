#!/usr/bin/env python
"""W5 stage 4: each track's OWN rotation rate -- measured, reported, not fed back.

THREE THINGS THIS BUYS, and the first is the one W5 could not otherwise have.

**1. The only external-truth check available on the real data.**  There is no
ground truth for tracks of real active regions; the synthetic fixture is the
only place a lineage can be scored against a designed answer.  But the Sun's
surface differential rotation is known independently of this project, so "do
tens of thousands of tracks reproduce the published profile?" is a
known-answer question about a quantity nobody labelled.  A tracker that
stitches noise together cannot pass it.

**2. OUTLINE W10(ii)'s mechanism discriminator**, which that section says comes
nearly free: nests give the surface differential-rotation rate at each nest's
latitude, a dynamo wave gives latitude independence, Rossby waves give a
specific non-rotational dependence, giant cells give a deep rate.

**3. The per-object covariate W6 needs** for sunspot-versus-plage.  The
predicted drift under each pre-registered law is written beside the measured
one, at the track's own mean latitude, so W6's comparison is a column
subtraction and not a re-derivation.

WHERE THAT COMPARISON IS POSSIBLE AT ALL, WITH THE NUMBER.  ``allen`` and
``howard`` differ by **0.114 deg/day at the equator** and agree to **0.01
deg/day by |lat| 30**.  Sunspot-versus-plage is an EQUATORIAL measurement;
looking for it at mid latitudes is looking where the laws do not differ.  And
none of the four pre-registered laws is citeable to a sunspot paper -- sunpy
documents ``allen`` only as "Allen's Astrophysical Quantities" -- so W5 labels
it as sunpy does and leaves any sunspot-rate claim to a workstream that has
re-read a sunspot paper first (defect D24).

IT IS NEVER FED BACK.  ``track/rotation.py`` does not import
``track/drift.py``; ``verify_w5.py`` reads the source to check it still does
not; ``preregistered.tracker.drift`` says so in the hashed config.  Fitting a
rotation law to the data the longitude statistic is then computed on is the
2003 error (hard rule 7).

    python pipelines/measure_track_drift.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai.io import tables                                    # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402
from stereo_butterflai.track import drift as D                             # noqa: E402

from _w3_common import science_frames                                      # noqa: E402
from _w5_common import (drift_path, drift_profile_path, lat_bins,          # noqa: E402
                        nodes_path, set_tag, track_dir, track_sets,
                        tracker, tracks_path, work_hash_track)
from stereo_butterflai.config import load_config                           # noqa: E402

KEY = ("detector", "rung", "min_area_deg2", "eps_split", "rotation_law",
       "max_gap_frames")


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.parse_args()

    cfg = load_config()
    trkr = tracker()
    whash = work_hash_track()
    laws = tuple(cfg.preregistered.rotation_laws)
    policies = (str(trkr["identity_policy"]), str(trkr["identity_alternate"]))
    fit_policy = str(trkr["drift_policy"])

    frames = science_frames().reset_index(drop=True)[["frame_index", "t_obs"]]
    nodes = pd.read_parquet(nodes_path())
    trk = pd.read_parquet(tracks_path())

    print("W5 stage 4: per-track drift -- an OUTPUT, never an input")
    print(f"  work hash   {whash[:16]}")
    print(f"  fitted on   {fit_policy}-policy tracks "
          f"(no internal merge or split, so no centroid teleport)")
    print(f"  laws        {list(laws)}")

    out = []
    for ts in track_sets():
        sel = np.ones(len(nodes), dtype=bool)
        for k in KEY:
            sel &= nodes[k].to_numpy() == ts[k]
        g = nodes.loc[sel]
        if not len(g):
            continue
        for pol in policies:
            col = f"track_id_{pol}"
            if col not in g.columns:
                continue
            d = D.track_drifts(g.rename(columns={col: "track_id"}),
                               frames, policy=pol, laws=laws)
            for k in KEY:
                d[k] = ts[k]
            d["role"] = ts["role"]
            d["primary"] = bool(ts["primary"] and pol == policies[0])
            out.append(d)

    drifts = pd.concat(out, ignore_index=True)

    # Viewing covariates, so the instrumental confound can be looked at.
    keep = list(KEY) + ["policy", "track_id", "mu_centroid_mean",
                        "n_near_side_nodes", "n_far_side_nodes", "n_nodes"]
    drifts = drifts.merge(trk[keep], on=list(KEY) + ["policy", "track_id"],
                          how="left")
    drifts["near_side_frac"] = (
        drifts["n_near_side_nodes"]
        / (drifts["n_near_side_nodes"] + drifts["n_far_side_nodes"]))
    tables.write_table(drifts, drift_path())
    print(f"\n  {len(drifts)} drift fits -> {drift_path()}")

    # ---- the profile, on the PRIMARY cell under the fitting policy --------
    # The profile is a measurement of the PRODUCT, so it is built from the
    # primary track set under the fitting policy and nothing else.  Pooling
    # the sensitivity sets would average four rotation laws' tracks together
    # and call the result one profile.
    sub = drifts[drifts["primary"] & (drifts["policy"] == fit_policy)]
    prof = D.drift_profile(sub, lat_bins(), laws)
    tables.write_table(prof, drift_profile_path())
    print(f"  {len(prof)} latitude bins -> {drift_profile_path()}")

    fin = sub.dropna(subset=["drift_deg_per_day"])
    with_err = fin.dropna(subset=["drift_err"])
    print(f"\nTHE PRODUCT's tracks: {len(sub)} fits, "
          f"{len(fin)} with a slope, {len(with_err)} with an error bar")
    print(f"  span      median {fin.drift_span_days.median():.2f} d, "
          f"p90 {fin.drift_span_days.quantile(0.9):.2f} d, "
          f"max {fin.drift_span_days.max():.2f} d")
    print("\n  measured drift against latitude (MEDIAN, the estimator of")
    print("  record -- see drift.drift_profile for why the inverse-variance")
    print("  mean is NOT usable on fits this short):")
    print("    lat     n   measured +/- err      " +
          "  ".join(f"{l:>9s}" for l in laws))
    for r in prof.itertuples(index=False):
        if not np.isfinite(r.drift_median):
            continue
        preds = "  ".join(f"{getattr(r, f'pred_{l}'):9.3f}" for l in laws)
        print(f"   {r.lat_mid:5.1f} {r.n_tracks:6d}   "
              f"{r.drift_median:7.3f} +/- {r.drift_median_err:.3f}   {preds}")
    fin = prof[np.isfinite(prof["drift_median"])]
    if len(fin) > 2:
        off = float((fin["drift_median"] - fin["pred_howard"]).median())
        shape = float(np.corrcoef(fin["drift_median"],
                                  fin["pred_howard"])[0, 1])
        print(f"\n  against {laws[0]}: median offset {off:+.3f} deg/day, "
              f"shape correlation {shape:.4f}")
        print("  THE SHAPE IS THE CHECK.  No rotation law was fitted to this")
        print("  project's data (hard rule 7); the laws are sunpy's by name.")
        print("  An offset is a tracker/centroid systematic to report, not a")
        print("  new rotation rate -- W5 does not publish one.")

    # ---- the confound check: is any of this the instrument? ---------------
    conf = D.confound_table(sub, by="mu_centroid_mean",
                            bins=np.linspace(0.0, 1.0, 11),
                            law=str(trkr["rotation_law"]))
    conf.to_parquet(track_dir() / "drift_confound_w5.parquet", index=False)
    print("\n  residual from the pre-registered law, against mean mu to the")
    print("  winning observer -- a trend here is the instrument, not the Sun:")
    for r in conf.itertuples(index=False):
        if not r.n:
            continue
        print(f"    mu {r.bin_lo:4.2f}-{r.bin_hi:4.2f}  n {int(r.n):6d}  "
              f"residual {r.residual_median:+.4f} "
              f"(mean {r.residual_mean:+.4f} +/- {r.residual_err:.4f})")

    eq = prof[np.abs(prof["lat_mid"]) <= 5.0]
    if len(eq):
        print("\n  EQUATORIAL BIN -- the only place sunspot-like and "
              "magnetic-feature")
        print("  rates differ enough to tell apart (0.114 deg/day):")
        for r in eq.itertuples(index=False):
            print(f"    lat {r.lat_mid:+.1f}  measured {r.drift_median:.4f} "
                  f"+/- {r.drift_median_err:.4f}   "
                  + "  ".join(f"{l} {getattr(r, f'pred_{l}'):.4f}"
                              for l in laws))

    write_manifest(track_dir() / "drift.manifest.json", build_manifest(
        step="W5",
        inputs=[nodes_path(), tracks_path()],
        outputs=[drift_path(), drift_profile_path()],
        params={"track_section_hash": whash, "laws": list(laws),
                "fit_policy": fit_policy, "n_fits": int(len(drifts)),
                "note": "Measured drift is an OUTPUT.  It is never fed back "
                        "into prediction: fitting a rotation law to the data "
                        "the longitude statistic is then computed on is the "
                        "2003 error (hard rule 7).  track/rotation.py does "
                        "not import track/drift.py and verify_w5.py checks "
                        "that it still does not."}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
