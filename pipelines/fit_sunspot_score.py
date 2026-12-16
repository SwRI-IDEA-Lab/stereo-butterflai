#!/usr/bin/env python
"""W6 stage 4: the sunspot-likelihood score -- a COVARIATE, never a cut.

``P(has sunspot group | EUV track features)``, fitted on the matched
near-side population and attached to EVERY EUV track, near side and far.
OUTLINE section 0 fixes its use: as a weight or a stratification variable --
"repeat the measurement in score quintiles" -- and never as a filter.
``preregistered.crosslink.score.may_select`` is validated false, and this
stage writes a score column; it removes nothing.

**Per track** (PI decision Q3, 2026-12-16), because W6 runs after tracking so
that every judgement is made on a whole track rather than one frame.  Positive
if ANY near-side epoch of the track contains a KMAS group.

**Exposure is a feature, and that is the design.**  A track that spent two
frames on the near side had two chances to be matched; one that spent forty
had forty.  Without ``n_near_side_nodes`` in the model the first is scored
spotless for lack of chances rather than for lack of spots -- and the score
then measures visibility, which rotates at exactly the Carrington rate, which
is hazard H1's period.  The config validator refuses a feature list without
it.

**Out of sample by Carrington-rotation parity, not a random row split.**
Rows inside one track are not independent; a random split puts the same region
on both sides of the fold and leaks the answer.  W3b's guard 2, one workstream
later and for the same reason.

**Why plain logistic regression.**  The score is a covariate whose calibration
has to be arguable against emission angle, and a model whose coefficients can
be printed is one whose leakage can be argued about.  A stronger learner would
buy accuracy the analysis never spends and cost the interpretability it does.

    python pipelines/fit_sunspot_score.py
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai.crosslink import score as S                      # noqa: E402
from stereo_butterflai.io import tables                                 # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest # noqa: E402

from _w5_common import set_tag, tracks_path                             # noqa: E402
from _w6_common import (calibration_path, crosslink, crosslink_sets,    # noqa: E402
                        links_path, mu_bins, primary_crosslink_set,
                        score_path, work_hash_crosslink, xl_dir)


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--all-sets", action="store_true",
                    help="score every track set, not only the product one")
    a = ap.parse_args()

    xl = crosslink()
    sc = xl["score"]
    whash = work_hash_crosslink()
    features = list(sc["features"])
    nq = int(sc["quintiles"])

    links_all = pd.read_parquet(links_path())
    tracks_all = pd.read_parquet(tracks_path())

    sets = crosslink_sets() if a.all_sets else [primary_crosslink_set()]
    print("W6 stage 4: the sunspot-likelihood score")
    print(f"  work hash  {whash[:16]}")
    print(f"  label      {sc['label']}")
    print(f"  model      {sc['model']}, out of sample by {sc['split_sample']}")
    print(f"  may_select {sc['may_select']}   (a covariate, never a cut)")
    print("\n  features, and why each is in the model:")
    for f in features:
        print(f"    {f:28s} {S.FEATURE_HELP.get(f, '')}")

    from _w5_common import nodes_path
    nodes_all = pd.read_parquet(nodes_path())
    out_rows, calib_rows, coefs_all = [], [], {}
    for ts in sets:
        tag = set_tag(ts)
        links = links_all.loc[links_all["set_tag"] == tag]
        tr = tracks_all.loc[tracks_all["set_tag"] == tag]
        if not len(links) or not len(tr):
            print(f"  {tag}: no cross-link or no tracks -- skipped")
            continue
        nodes = nodes_all.loc[nodes_all["set_tag"] == tag]

        for pol in sorted(tr["policy"].unique()):
            feat = S.build_features(tr, links, policy=pol, nodes=nodes)
            n_pos = int(feat["has_kmas_group"].sum())
            if n_pos < 20:
                print(f"  {tag} / {pol}: only {n_pos} positives -- not fitted")
                continue
            fitted = S.fit_score(feat, features)
            fitted["score_quintile"] = S.quintiles(fitted["score"], nq)
            fitted["set_tag"] = tag
            keep = [c for c in S.SCORE_COLUMNS if c in fitted.columns]
            out_rows.append(fitted[keep])
            coefs_all[f"{tag}|{pol}"] = fitted.attrs.get("coefficients", {})

            base = float(fitted["has_kmas_group"].mean())
            oos = float(fitted["scored_out_of_sample"].mean())
            print(f"\n  {tag} / {pol}")
            print(f"    {len(fitted)} tracks, {n_pos} with a KMAS group "
                  f"({100 * base:.2f}% base rate)")
            print(f"    {100 * oos:.1f}% scored by a model that never saw "
                  f"their own rotation half")

            # Calibration against emission angle -- MITIGATION 2's table.
            # `fitted` is built FROM the track table, so it already carries
            # mu_centroid_mean; merging the track table back in would create
            # a suffixed duplicate and lose the column by its own name.
            c = S.calibration_by(fitted.dropna(subset=["mu_centroid_mean"]),
                                 by="mu_centroid_mean", bins=mu_bins())
            c.insert(0, "set_tag", tag)
            c.insert(1, "policy", pol)
            iv = c.pop("bin")
            c.insert(2, "mu_lo", [float(x.left) for x in iv])
            c.insert(3, "mu_hi", [float(x.right) for x in iv])
            calib_rows.append(c)

            print("    calibration against mu to the WINNING observer:")
            for r in c.itertuples(index=False):
                if r.n:
                    print(f"      mu {r.mu_lo:4.2f}-{r.mu_hi:4.2f}  "
                          f"n={int(r.n):6d}  score {r.mean_score:.3f}  "
                          f"observed {r.observed_rate:.3f}  "
                          f"gap {r.calibration_gap:+.3f}")

            q = fitted.groupby("score_quintile")["has_kmas_group"].agg(
                ["size", "mean"])
            print("    score quintiles (how OUTLINE says W10 must use it):")
            for k, r in q.iterrows():
                print(f"      Q{int(k)}  n={int(r['size']):6d}  "
                      f"observed rate {r['mean']:.4f}")

    if not out_rows:
        print("\nnothing scored")
        return 1
    scores = pd.concat(out_rows, ignore_index=True)
    tables.write_table(scores, score_path())
    calib = pd.concat(calib_rows, ignore_index=True)
    tables.write_table(calib, calibration_path())
    print(f"\n  {len(scores)} scored tracks -> {score_path()}")
    print(f"  {len(calib)} calibration bins -> {calibration_path()}")
    print("\n  IT SELECTS NOTHING.  Every track in the input is in the")
    print("  output, scored.  Hard rule 8 and OUTLINE section 0: cross-link")
    print("  and score, never filter.")

    write_manifest(xl_dir() / "sunspot_score_w6.manifest.json",
                   build_manifest(
        step="W6", inputs=[links_path(), tracks_path()],
        outputs=[score_path(), calibration_path()],
        params={"crosslink_section_hash": whash,
                "n_scored": int(len(scores)),
                "features": features, "model": str(sc["model"]),
                "split_sample": str(sc["split_sample"]),
                "may_select": False,
                "coefficients": json.loads(json.dumps(coefs_all)),
                "note": "Per-track sunspot-likelihood score, positive if any "
                        "near-side epoch contains a KMAS group, with "
                        "near-side exposure as a FEATURE so a briefly-visible "
                        "track is not scored spotless for lack of chances.  "
                        "Out of sample by Carrington-rotation parity: rows "
                        "inside one track are not independent.  A COVARIATE, "
                        "never a cut."}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
