#!/usr/bin/env python
"""W6 stage 6: remove the emission-angle systematic from W5's drift profile.

**Why W6 and not W5.**  W5 measured the systematic and said what it costs: the
residual from the pre-registered law runs **-0.91 deg/day at mu 0.2-0.3 to
+0.27 at mu 0.9-1.0**, a swing of ~1.2 deg/day locked to emission angle, while
``allen`` and ``howard`` differ by only **0.114 deg/day at the equator** and
0.008 by |lat| 30.  The instrument is ten times anything a sunspot-versus-
plage comparison would be looking for, so W5's report handed W6 the job of
removing it first.

**What this does and does not do** (PI decision Q4, 2026-12-16).  It removes
the systematic and publishes the corrected profile, because W9's null and
W10's mechanism discriminator both need it.  It does **not** compare sunspot
drift to plage drift -- that is W10's -- and **publishes no rotation rate**.
Both are validated in the config, not merely intended.

**The mechanism, stated so the correction is not a black box.**  A detected
footprint is eroded at the limb, where contrast against the conditioned quiet
Sun is weakest, so the surviving pixels sit preferentially on the disk-centre
side and the centroid creeps that way.  The observers circulate in Carrington
longitude at exactly the Carrington rate, so that creep is apparent motion at
the period Headline B targets.

**No functional form is imposed.**  The correction is a per-mu-bin median
lookup, because nothing in the literature says what shape a centroid-erosion
bias should have and inventing one would be fitting a story.

**The median, never an inverse-variance mean** -- defect D28, found in exactly
this profile: neighbouring latitude bins at +1.249 and -1.937 deg/day carrying
error bars of +-0.010.

    python pipelines/correct_drift_mu.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai.io import tables                                 # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest # noqa: E402
from stereo_butterflai.track import drift_mu as DM                      # noqa: E402

from _w5_common import drift_path, lat_bins, set_tag                    # noqa: E402
from _w6_common import (crosslink, drift_corrected_path, drift_mu_path, # noqa: E402
                        primary_crosslink_set, separation_path,
                        work_hash_crosslink, xl_dir)


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.parse_args()

    xl = crosslink()
    dm = xl["drift_mu"]
    whash = work_hash_crosslink()
    if not dm["correct"]:
        print("preregistered.crosslink.drift_mu.correct is false; nothing to do")
        return 0

    dpath = drift_path()
    if not dpath.exists():
        print(f"{dpath} does not exist; run W5 stage 4 first")
        return 1
    drifts = pd.read_parquet(dpath)
    ts = primary_crosslink_set()
    tag = set_tag(ts)
    # The drift table carries the track-set key as separate columns rather
    # than a set_tag, so the primary is selected by those columns.  Picking
    # it with `primary == True` would work today and break the moment a
    # second product exists; naming the key is the same discipline as
    # `track_schema.KEY_COLUMNS`.
    d = drifts
    for col, want in (("detector", ts["detector"]), ("rung", ts["rung"]),
                      ("min_area_deg2", ts["min_area_deg2"]),
                      ("eps_split", ts["eps_split"]),
                      ("rotation_law", ts["rotation_law"]),
                      ("max_gap_frames", ts["max_gap_frames"])):
        if col in d.columns:
            d = d.loc[d[col] == want]
    # The drift POLICY is W5's own pre-registered choice (`drift_policy:
    # strict`): those tracks contain no internal merge or split, so no
    # centroid teleport from an envelope absorbing a neighbour enters the
    # fit.  The alternate is run below as sensitivity, never instead.
    from _w5_common import tracker as _tracker
    pol = str(_tracker()["drift_policy"])
    if "policy" in d.columns:
        d = d.loc[d["policy"] == pol]

    mu_col = None
    for c in ("mean_mu", "mu_mean", "mu_centroid_mean"):
        if c in d.columns:
            mu_col = c
            break
    if mu_col is None:
        print(f"the drift table has no mu column; columns are "
              f"{sorted(d.columns)}")
        return 1

    print("W6 stage 6: the emission-angle systematic, removed")
    print(f"  work hash  {whash[:16]}")
    print(f"  track set  {tag}   ({len(d)} drift fits, policy {pol})")
    print(f"  mu column  {mu_col}")
    print(f"  estimator  {dm['estimator']}   (never inverse-variance -- D28)")
    print(f"  publishes a rotation rate: {dm['publishes_rotation_rate']}")
    print(f"  compares sunspot vs plage: {dm['compares_spot_vs_plage']}  "
          f"(that is W10's)")

    bins = [float(x) for x in dm["mu_bins"]]
    corr = DM.fit_mu_residual(d, bins=bins, mu_col=mu_col)
    print("\n  THE SYSTEMATIC, re-measured on the same tracks W5 fitted:")
    print(f"    {'mu bin':>14s} {'n':>7s} {'residual':>11s} {'err':>9s}")
    for r in corr.itertuples(index=False):
        if r.n_tracks:
            print(f"    {r.mu_lo:5.2f}-{r.mu_hi:5.2f} {r.n_tracks:7d} "
                  f"{r.residual_median:+11.4f} {r.residual_err:9.4f}")
    fin = corr.dropna(subset=["residual_median"])
    swing = (float(fin["residual_median"].max()
                   - fin["residual_median"].min()) if len(fin) else np.nan)
    print(f"\n    swing across mu: {swing:.4f} deg/day")

    applied = DM.apply_mu_correction(d, corr, mu_col=mu_col)
    prof = DM.corrected_profile(applied, lat_bins())
    sep = DM.separation_context()

    tables.write_table(corr, drift_mu_path())
    tables.write_table(prof, drift_corrected_path())
    tables.write_table(sep, separation_path())

    print("\n  THE CORRECTED LATITUDE PROFILE, beside the raw one:")
    print(f"    {'lat':>6s} {'n':>7s} {'raw':>10s} {'corrected':>11s} "
          f"{'applied':>9s} {'howard':>9s}")
    for r in prof.itertuples(index=False):
        if r.n_tracks:
            print(f"    {r.lat_mid:6.1f} {r.n_tracks:7d} "
                  f"{r.drift_median_raw:+10.4f} "
                  f"{r.drift_median_corrected:+11.4f} "
                  f"{r.correction_applied:+9.4f} {r.pred_howard:+9.4f}")

    cov = float(applied["mu_corrected"].mean())
    print(f"\n  {100 * cov:.1f}% of fits fell in a mu bin with a measurement "
          f"and were corrected; the rest keep their raw drift and are "
          f"flagged, so the two profiles describe the same population.")

    print("\n  WHAT THIS BUYS W10, as a table rather than a sentence:")
    print(f"    {'lat':>6s} " + " ".join(f"{c:>9s}" for c in sep.columns
                                         if c not in ("lat",
                                                      "allen_is_a_sunspot_law")))
    for r in sep.itertuples(index=False):
        vals = " ".join(
            f"{getattr(r, c):+9.4f}" for c in sep.columns
            if c not in ("lat", "allen_is_a_sunspot_law"))
        print(f"    {r.lat:6.1f} {vals}")
    print("    `allen` is listed because W5 listed it, NOT because it is a")
    print("    sunspot law -- sunpy documents it as Allen's *Astrophysical")
    print("    Quantities*, and calling it a sunspot rate without re-reading")
    print("    a sunspot paper would repeat defect D24 exactly.")

    write_manifest(xl_dir() / "drift_mu_w6.manifest.json", build_manifest(
        step="W6", inputs=[dpath],
        outputs=[drift_mu_path(), drift_corrected_path(), separation_path()],
        params={"crosslink_section_hash": whash, "set_tag": tag,
                "drift_policy": pol, "n_fits": int(len(d)),
                "mu_column": mu_col, "estimator": str(dm["estimator"]),
                "residual_swing_deg_per_day": swing,
                "fraction_corrected": cov,
                "publishes_rotation_rate": False,
                "compares_spot_vs_plage": False,
                "note": "The emission-angle systematic W5 measured, removed "
                        "by a per-mu-bin MEDIAN lookup -- no functional form "
                        "imposed, because nothing in the literature says what "
                        "shape a centroid-erosion bias should have.  The "
                        "corrected drift is still an OUTPUT and is never fed "
                        "back into prediction (hard rules 7 and 15)."}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
