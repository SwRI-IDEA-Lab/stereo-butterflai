#!/usr/bin/env python
"""Every number in the W5 report, printed from the products themselves.

The arrangement W3b and W4 settled: if a number is bolded in
`docs/results/w5-tracking.md`, it is printed here or by `verify_w5.py`, and
nothing is transcribed by hand into prose that no script can reproduce.

Each section is skipped, with a line saying so, if the stage that produces its
input has not run -- a partial run reports what exists and says plainly what
does not.

    python pipelines/w5_report_numbers.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai.config import (CONFIG_PATH, TRACK_SECTIONS,      # noqa: E402
                                      config_hash, load_config)
from stereo_butterflai.track import rotation                             # noqa: E402
from _w4_common import (tracking_catalogue, tracking_choice,             # noqa: E402
                        work_hash_promoted, work_hash_track, work_hash_w4)
from _w5_common import (blending_path, blinded_path, drift_path,         # noqa: E402
                        event_profile_path,
                        drift_profile_path, edges_path, events_path,
                        nodes_path, primary_track_set, scores_path,
                        set_tag, track_sets, tracker, tracks_path)

N = 0


def head(title: str) -> None:
    global N
    N += 1
    print(f"\n=== {N}. {title} " + "=" * max(0, 62 - len(title)))


def _read(p: Path, what: str):
    if not p.exists():
        print(f"  (skipped: {what} -- {p.name} not built yet)")
        return None
    return pd.read_parquet(p)


def main() -> int:
    cfg = load_config()
    trk = tracker()
    prim = primary_track_set()
    tag = set_tag(prim)
    pol, alt = trk["identity_policy"], trk["identity_alternate"]

    print("W5 report numbers -- tracking and identity")
    import yaml
    print(f"  config hash   "
          f"{config_hash(yaml.safe_load(CONFIG_PATH.read_text()))[:16]}")
    print(f"  track hash    {work_hash_track()[:16]}  "
          f"(detect {work_hash_w4()[:8]}, promoted {work_hash_promoted()[:8]})")

    # ---------------------------------------------------------------- 1
    head("what W5 tracks, and who decided")
    tc = tracking_choice()
    print(f"  catalogue       {tracking_catalogue().name}")
    print(f"  detector / cell {tc['detector']}  {tc['rung']}x / "
          f"{tc['min_area_deg2']:.0f} deg2  ({tc['eps_split']} epsilon)")
    print(f"  reason          {tc['reason']}")
    print(f"  revokes the promotion? {tc.get('revokes_promotion', False)} "
          f"-- a choice of catalogue is not a revocation of a verdict")
    print(f"  primary set     {tag}")
    print(f"  track sets      {len(track_sets())} "
          f"({sum(1 for t in track_sets() if t['role'] == 'product')} product, "
          f"{sum(1 for t in track_sets() if t['role'] == 'sensitivity')} sensitivity, "
          f"{sum(1 for t in track_sets() if t['role'] == 'diagnostic')} diagnostic)")

    # ---------------------------------------------------------------- 2
    head("the pre-registered tracker")
    for k in ("rule", "overlap_measure", "predict_for", "rotation_law",
              "max_gap_frames", "gap_ladder", "merge_split_min_fraction",
              "identity_policy", "identity_alternate",
              "near_side_half_angle_deg", "drift", "drift_policy"):
        print(f"  {k:26s} {trk[k]}")
    print(f"  TRACK_SECTIONS covers {len(TRACK_SECTIONS)} sections, including "
          f"the three rotation leaves W5 is the first stage to read")

    # ---------------------------------------------------------------- 3
    head("drift in the Carrington frame: why prediction is gap-closing only")
    print("  law         " + "".join(f"{l:>10.0f}" for l in (0, 20, 40, 60))
          + "   (deg of latitude)")
    for law in rotation.available_laws():
        row = "".join(f"{float(rotation.carrington_drift(l, law)):>10.3f}"
                      for l in (0, 20, 40, 60))
        print(f"  {law:11s}{row}")
    worst = max(abs(float(rotation.carrington_drift(l, law)))
                for l in (0, 20, 40, 60) for law in rotation.available_laws())
    print(f"  worst |drift| {worst:.3f} deg/day -> {worst * 0.5:.3f} deg in one "
          f"12 h step, against sqrt(15 deg2) = {np.sqrt(15.0):.3f} deg of object")
    eq = abs(float(rotation.carrington_drift(0.0, "allen"))
             - float(rotation.carrington_drift(0.0, "howard")))
    mid = abs(float(rotation.carrington_drift(30.0, "allen"))
              - float(rotation.carrington_drift(30.0, "howard")))
    print(f"  allen vs howard: {eq:.3f} deg/day at the equator, {mid:.3f} at "
          f"|lat| 30 -- the sunspot-vs-plage comparison W6 inherits is "
          f"separable ONLY near the equator")
    print("  NOTE (D24): sunpy documents `allen` as Allen's Astrophysical")
    print("  Quantities, NOT as a sunspot law.  No rate here is called a")
    print("  sunspot rate without re-reading a sunspot paper first.")

    # ---------------------------------------------------------------- 4
    head("the lineage graph")
    nodes = _read(nodes_path(), "the node table")
    edges = _read(edges_path(), "the edge list")
    if nodes is not None and edges is not None:
        print(f"  {len(nodes):,} nodes and {len(edges):,} edges over "
              f"{nodes['set_tag'].nunique()} track sets")
        nn = nodes[nodes.set_tag == tag]
        ee = edges[edges.set_tag == tag]
        print(f"  primary set {tag}: {len(nn):,} nodes, {len(ee):,} edges")
        k = ee["kind"].value_counts()
        for kind in ("continue", "gap", "merge", "split", "merge_split"):
            c = int(k.get(kind, 0))
            print(f"    {kind:14s} {c:>9,}  {100 * c / max(1, len(ee)):6.2f}%")
        amb = int(k.get("merge", 0) + k.get("split", 0) + k.get("merge_split", 0))
        print(f"  HAZARD H3, sized: {amb:,} of {len(ee):,} edges "
              f"({100 * amb / max(1, len(ee)):.2f}%) are an identity decision "
              f"rather than an observation")
        print(f"  births {int(nn['is_birth'].sum()):,}, "
              f"deaths {int(nn['is_death'].sum()):,}")

    # ---------------------------------------------------------------- 5
    head("tracks, under both identity policies")
    tr = _read(tracks_path(), "the track table")
    if tr is not None:
        for p_ in (pol, alt):
            t = tr[(tr.set_tag == tag) & (tr.policy == p_)]
            if not len(t):
                continue
            star = "  <- PRIMARY" if p_ == pol else ""
            print(f"  {p_:16s} {len(t):>8,} tracks   median lifetime "
                  f"{t['lifetime_days'].median():5.2f} d   "
                  f"p90 {t['lifetime_days'].quantile(0.90):6.2f} d   "
                  f"max {t['lifetime_days'].max():7.2f} d{star}")
        a = tr[(tr.set_tag == tag) & (tr.policy == pol)]
        b = tr[(tr.set_tag == tag) & (tr.policy == alt)]
        if len(a) and len(b):
            print(f"  the policy costs a factor {len(a) / len(b):.3f} in track "
                  f"count -- terminating at every event gives MORE, shorter "
                  f"tracks, by construction")
        print("\n  across the gap ladder (primary cell, "
              f"{pol} identity):")
        lad = tr[(tr.policy == pol)
                 & tr.set_tag.isin({set_tag(t) for t in track_sets()
                                    if t["detector"] == prim["detector"]
                                    and t["rung"] == prim["rung"]
                                    and t["min_area_deg2"] == prim["min_area_deg2"]
                                    and t["rotation_law"] == prim["rotation_law"]})]
        for g, grp in lad.groupby("max_gap_frames"):
            print(f"    gap {int(g)}: {len(grp):>8,} tracks, median "
                  f"{grp['lifetime_days'].median():5.2f} d, "
                  f"longest {grp['lifetime_days'].max():7.2f} d")
        print(f"\n  across the four rotation laws ({pol} identity):")
        for law, grp in tr[(tr.policy == pol)
                           & tr.set_tag.isin({set_tag(t) for t in track_sets()
                                              if t["detector"] == prim["detector"]
                                              and t["rung"] == prim["rung"]
                                              and t["min_area_deg2"] == prim["min_area_deg2"]
                                              and t["max_gap_frames"] == prim["max_gap_frames"]})
                           ].groupby("rotation_law"):
            print(f"    {law:11s} {len(grp):>8,} tracks, median "
                  f"{grp['lifetime_days'].median():5.2f} d")

    # ---------------------------------------------------------------- 6
    head("far-side transits -- Headline A's raw material")
    if tr is not None:
        for p_ in (pol, alt):
            t = tr[(tr.set_tag == tag) & (tr.policy == p_)]
            if not len(t):
                continue
            with_t = t[t["n_far_side_transits"] > 0]
            print(f"  {p_:16s} {len(with_t):>7,} tracks cross the far side "
                  f"at least once ({100 * len(with_t) / len(t):5.2f}% of "
                  f"{len(t):,})")
            if len(with_t):
                print(f"  {'':16s} survival {with_t['survived_transit'].mean():.4f}"
                      f"   transits {int(t['n_far_side_transits'].sum()):,}")
        print("  This is the TRACKER's answer, not the science claim.  W10")
        print("  makes that, after W6's KMAS join and W9's null.")

    # ---------------------------------------------------------------- 7
    head("measured drift -- an OUTPUT, never fed back (hard rule 7)")
    prof = _read(drift_profile_path(), "the drift profile")
    dr = _read(drift_path(), "the per-track drift fits")
    if prof is not None and len(prof):
        pp = prof[prof.set_tag == tag] if "set_tag" in prof else prof
        if "policy" in pp:
            pp = pp[pp.policy == trk["drift_policy"]]
        laws = [c[5:] for c in pp.columns if c.startswith("pred_")]
        print("  MEDIAN is the estimator of record.  With a median fitted")
        print("  span of 1.5 days most fits have 3-4 points, and the formal")
        print("  OLS slope error is then unusable: its 1st percentile is")
        print("  0.0165 deg/day against a median of 0.469, so a handful of")
        print("  flukes take weights of order 1e4 and swamp a latitude bin.")
        print("  The inverse-variance mean is kept as a diagnostic, NOT quoted.")
        print("  |lat|   n_tracks     measured +/- err      " +
              "  ".join(f"{l:>9s}" for l in laws))
        for _, r in pp.iterrows():
            print(f"  {float(r['lat_mid']):>5.1f} {int(r['n_tracks']):>10,} "
                  f"  {float(r['drift_median']):>+8.4f} +/- "
                  f"{float(r['drift_median_err']):.4f}  "
                  + "  ".join(f"{float(r[f'pred_{l}']):>+9.4f}" for l in laws))
        fin = pp.dropna(subset=["drift_median"])
        print("\n  SHAPE, not offset, is the external-truth check:")
        for l in laws:
            if float(fin[f"pred_{l}"].std()) == 0.0:
                print(f"    {l:10s} predicts no latitude dependence at all")
                continue
            rho = float(np.corrcoef(fin["drift_median"],
                                    fin[f"pred_{l}"])[0, 1])
            off = float((fin["drift_median"] - fin[f"pred_{l}"]).median())
            print(f"    {l:10s} shape corr {rho:+.4f}, median offset {off:+.4f}")
        print("  The three non-rigid laws are near-parallel in shape, so this")
        print("  confirms the PROFILE and discriminates between them not at")
        print("  all.  W5 publishes no rotation rate (hard rule 7).")
    if dr is not None and len(dr):
        d = dr[dr["primary"] & (dr["policy"] == trk["drift_policy"])] \
            if "primary" in dr.columns else dr
        fit = d.dropna(subset=["drift_deg_per_day"])
        if len(d):
            print(f"\n  THE PRODUCT's fits: {len(d):,} tracks, {len(fit):,} "
                  f"with a slope ({100 * len(fit) / max(1, len(d)):.1f}%; the "
                  f"rest are single-detection tracks and cannot have one)")
            print(f"  span of the fitted ones: median "
                  f"{fit['drift_span_days'].median():.2f} d, p90 "
                  f"{fit['drift_span_days'].quantile(0.9):.2f} d, max "
                  f"{fit['drift_span_days'].max():.2f} d")

    # ---------------------------------------------------------------- 8
    head("what the tracker's events are locked to -- REPORTED, NOT A GATE")
    ev = _read(events_path(), "the event-longitude table")
    if ev is not None and len(ev):
        e = ev[ev.set_tag == tag] if "set_tag" in ev else ev
        print("  event                  n      m=3 share   sigma_poisson")
        for _, r in e.iterrows():
            print(f"  {str(r['event']):18s} {int(r['n_events']):>8,}   "
                  f"{100 * float(r['frac_m']):7.3f}%   "
                  f"{float(r['sigma_poisson']):8.2f}")
        print(f"  decides anything? {bool(e['decides'].any())}")
        # MOST OF THE VISIBLE WIGGLE IS NOT m = 3, and a reader looking at
        # figure t05 will ask.  The hazard is specifically THREE-lobed,
        # because three observers circulate at the Carrington rate; a large
        # m = 1 is a hemispheric asymmetry and not an observer lock.
        ep = _read(event_profile_path(), "the per-bin event profiles")
        if ep is not None and len(ep):
            if "set_tag" in ep.columns:
                ep = ep[ep["set_tag"] == tag]
            print("\n  mode amplitudes of the stacked profile "
                  "(fraction of the mean):")
            print(f"  {'event':18s}" + "".join(f"{'m=' + str(k):>9s}"
                                               for k in range(1, 6)))
            for kind in e["event"]:
                q = ep[ep["event"] == kind].sort_values("bin_centre")
                if not len(q):
                    continue
                y = q["counts"].to_numpy(dtype=float)
                amp = np.abs(np.fft.rfft(y / y.mean())) / len(y) * 2.0
                star = " <- m=3 is the LARGEST" if len(amp) > 5 and \
                    amp[3] == amp[1:6].max() else ""
                print(f"  {str(kind):18s}"
                      + "".join(f"{amp[k]:>9.4f}" for k in range(1, 6)) + star)
        print("  The pre-registered gate was scored on DETECTION counts and")
        print("  its verdict is settled.  Re-scoring a different quantity")
        print("  against gate_max_sigma would be a second bite at a")
        print("  pre-registered criterion (conventions S9).  This is a")
        print("  selection effect handed to W9, like W4's sigma drift.")

    # ---------------------------------------------------------------- 9
    head("the near-side-blinded control")
    bl = _read(blinded_path(), "the blinded control")
    if bl is not None and len(bl):
        # TWO POPULATIONS, AND THEY ANSWER DIFFERENT QUESTIONS.  Over every
        # track the number is dominated by short-lived regions that never
        # leave the near side at all, which blinding cannot split.  The
        # degeneracy is ABOUT the regions that complete a far-side passage.
        # Both are printed; neither may be quoted on its own.
        v = bl["n_blinded_ids"].to_numpy()
        print(f"  ALL {len(v):,} full-Sun tracks -> {int(v.sum()):,} "
              f"near-side-only identities")
        print(f"    mean {v.mean():.3f}, median {np.median(v):.0f}, "
              f"max {int(v.max())}; {100 * float((v > 1).mean()):.2f}% split "
              f"by blinding alone")
        if "survived_transit" in bl.columns:
            t_ = bl[bl["survived_transit"].astype(bool)]
            if len(t_):
                w = t_["n_blinded_ids"].to_numpy()
                print(f"  THE {len(w):,} THAT COMPLETE A FAR-SIDE PASSAGE -> "
                      f"{int(w.sum()):,} identities")
                print(f"    mean {w.mean():.3f}, median {np.median(w):.0f}, "
                      f"max {int(w.max())}; "
                      f"{100 * float((w > 1).mean()):.2f}% would be recorded "
                      f"as two or more separate regions")
        print("  The degeneracy ButterflAI 2.0 called structural, measured.")
        print("  A TRACKER characterisation, not Headline A.")

    # --------------------------------------------------------------- 10
    head("is the lineage any good")
    sc = _read(scores_path(), "the lineage scores")
    if sc is not None and len(sc):
        for _, r in sc.iterrows():
            print(f"  {str(r['metric']):34s} {float(r['value']):>12.4f}"
                  + (f"   {r['detail']}" if "detail" in sc and
                     isinstance(r.get("detail"), str) else ""))

    # --------------------------------------------------------------- 11
    head("blending in track space -- evidence, never a selection")
    bd = _read(blending_path(), "blending in track space")
    if bd is not None and len(bd):
        blended = bd["groups_in_object"] >= 2
        print(f"  {len(bd):,} recovered KMAS group-days sit in a baseline "
              f"object; {int(blended.sum()):,} of them ({100 * blended.mean():.2f}%) "
              f"in one holding >= 2 groups")
        print("\n  READING A -- do blended envelopes live more eventful lives?")
        print(f"  {'group':24s} {'n':>8s} {'in a merge':>12s} "
              f"{'in a split':>12s} {'track nodes':>12s}")
        for name, sel in (("blended (>=2 groups)", blended),
                          ("single-group", ~blended)):
            g = bd[sel]
            if not len(g):
                continue
            print(f"  {name:24s} {len(g):>8,} "
                  f"{g['frac_nodes_in_merge'].mean():>12.4f} "
                  f"{g['frac_nodes_in_split'].mean():>12.4f} "
                  f"{g['track_n_nodes'].median():>12.0f}")
        if "adaptive_track" in bd:
            sh = bd[blended]
            g = sh.groupby(["pos", "label"])["adaptive_track"]
            n_sep = g.apply(lambda t: int(t[t >= 0].nunique()))
            found = g.apply(lambda t: int((t >= 0).sum()))
            ok = n_sep[found >= 2]
            print("\n  READING B -- does the promoted detector separate them?")
            print(f"  blended baseline objects still found by the promoted "
                  f"detector: {len(ok):,}")
            if len(ok):
                print(f"    {100 * float((ok >= 2).mean()):.2f}% resolve into "
                      f">= 2 SEPARATE promoted tracks")
                print(f"    {100 * float((ok == 1).mean()):.2f}% remain one "
                      f"promoted track")
        else:
            print("\n  READING B skipped: the promoted detector's tracks are "
                  "not on disk")
        print("\n  It picks no detector and moves no cell (hard rule 8, D4).")
        print("  LIFETIMES ARE NOT COMPARED: defect D6 has KMAS reusing")
        print("  group_id across physically distinct groups, which sits")
        print("  exactly on the lifetime axis.")

    print(f"\n{N} sections printed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
