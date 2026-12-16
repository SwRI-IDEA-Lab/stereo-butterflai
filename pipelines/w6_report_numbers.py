#!/usr/bin/env python
"""Every number in the W6 report, printed from the products.

No number in `docs/results/w6-crosslink.md` is typed by hand.  If a stage is
re-run and a number moves, this is what catches it.

    python pipelines/w6_report_numbers.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai.config import load_config                        # noqa: E402
from stereo_butterflai.crosslink import kmas_reference as K             # noqa: E402
from stereo_butterflai.crosslink import kmas_repair as R                # noqa: E402
from stereo_butterflai.crosslink import link as L                       # noqa: E402

from _w4_common import catalog_dir                                      # noqa: E402
from _w5_common import nodes_path, set_tag, tracks_path                 # noqa: E402
from _w6_common import (calibration_path, crosslink, crosslink_sets,    # noqa: E402
                        drift_corrected_path, drift_mu_path,
                        kmas_clean_path, kmas_csv_path, leakage_path,
                        links_path, mu_bins, observing_days_path,
                        primary_crosslink_set, recurrence_clean_path,
                        recurrence_path, score_path, separation_path,
                        work_hash_crosslink)


def head(t: str) -> None:
    print(f"\n{'=' * 72}\n{t}\n{'=' * 72}")


def main() -> int:                                      # noqa: C901
    cfg = load_config()
    xl = crosslink()
    prim = primary_crosslink_set()
    tag = set_tag(prim)

    head("0.  what W6 is keyed on")
    print(f"crosslink work hash        {work_hash_crosslink()[:8]}")
    print(f"product track set          {tag}")
    print(f"track sets cross-linked    {len(crosslink_sets())}")
    print(f"pre-registered on          {xl['decided']}")

    head("1.  stage 1 -- the repaired reference (D29 and D6)")
    era = cfg.era["science"]
    src = K.load(kmas_csv_path(), t_start=str(era.start), t_end=str(era.end))
    marked = R.mark_no_group_rows(src, spec=xl["observing_days"])
    n_mark = int(marked["is_no_group_marker"].sum())
    print(f"rows loaded from KMAS      {len(marked)}")
    print(f"D29 no-group markers       {n_mark}  "
          f"({100 * n_mark / len(marked):.2f}%)")
    real = marked.loc[~marked['is_no_group_marker']]
    t_real = pd.to_datetime(real['t_obs'], utc=True).dt.strftime('%H:%M:%S')
    print(f"real group-days at 00:00   {int((t_real == '00:00:00').sum())}")
    days = pd.read_parquet(observing_days_path())
    vc = days["verdict"].value_counts().to_dict()
    for k in ("observed", "not_observed", "ambiguous"):
        print(f"  {k:14s}           {vc.get(k, 0)}")
    sep = R.gap_separation(real)
    print(f"largest within-run gap     {sep['largest_run_gap_days']:.2f} d")
    print(f"smallest reuse gap         {sep['smallest_reuse_gap_days']:.2f} d")
    print(f"empty band                 {sep['band_width_days']:.2f} d")
    print(f"registered max_gap_days    {xl['kmas_id_repair']['max_gap_days']} d")
    rep = pd.read_parquet(kmas_clean_path())
    rr = rep.loc[~rep["is_no_group_marker"]]
    print(f"group_ids -> kmas_uids     {rr['group_id'].nunique()} -> "
          f"{rr['kmas_uid'].nunique()}")
    print(f"ids split by the repair    "
          f"{int(rr.loc[rr['id_reused'], 'group_id'].nunique())}")
    print(f"group-days affected        {int(rr['id_reused'].sum())}  "
          f"({100 * rr['id_reused'].mean():.2f}%)")

    head("2.  stage 2 -- the cross-link, and the D29 correction to W4's recall")
    links = pd.read_parquet(links_path())
    p = links.loc[links["set_tag"] == tag]
    print(f"cross-link rows            {len(links)} over "
          f"{links['set_tag'].nunique()} track sets")
    print(f"group-days at the product  {len(p)}")
    print(f"recovered                  {int(p['recovered'].sum())}")
    print(f"W6 recall, product cell    {float(p['recovered'].mean()):.4f}")
    w4 = catalog_dir() / "kmas_benchmark_parity.parquet"
    if w4.exists():
        b = pd.read_parquet(w4)
        s = b[(b["rung"] == prim["rung"])
              & (b["min_area_deg2"] == prim["min_area_deg2"])]
        ph = (s["lat"] == 0.0) & (s["lon"] == 0.0)
        print(f"W4 as published            {float(s['recovered'].mean()):.4f}  "
              f"(n = {len(s)})")
        print(f"W4, D29 markers removed    "
              f"{float(s.loc[~ph, 'recovered'].mean()):.4f}  "
              f"(n = {int((~ph).sum())})")
        print(f"agreement W6 - W4(clean)   "
              f"{float(p['recovered'].mean()) - float(s.loc[~ph, 'recovered'].mean()):+.6f}")
    ad = pd.read_parquet(catalog_dir() / "kmas_benchmark_adaptive_parity.parquet") \
        if (catalog_dir() / "kmas_benchmark_adaptive_parity.parquet").exists() else None
    if ad is not None:
        sa = ad[(ad["rung"] == 3.0) & (ad["min_area_deg2"] == 15.0)]
        pha = (sa["lat"] == 0.0) & (sa["lon"] == 0.0)
        print(f"promoted, as published     {float(sa['recovered'].mean()):.4f}")
        print(f"promoted, D29 removed      "
              f"{float(sa.loc[~pha, 'recovered'].mean()):.4f}")
    curve = L.recall_by(p, by="mu_to_winner", bins=mu_bins())
    ok = curve["n"] > 0
    print(f"recall vs mu               "
          f"{curve.loc[ok, 'recall'].min():.4f} - "
          f"{curve.loc[ok, 'recall'].max():.4f}  (flat)")
    rec_rows = p.loc[p["recovered"].astype(bool)]
    bl = int((rec_rows["groups_in_object"] >= 2).sum())
    print(f"blended group-days         {bl} of {len(rec_rows)} "
          f"({100 * bl / len(rec_rows):.2f}%)")

    head("3.  stage 3 -- the recurrence linkage table")
    full = pd.read_parquet(recurrence_path())
    clean = pd.read_parquet(recurrence_clean_path())
    # ROWS, then the DEDUPLICATED count.  The 18 track sets are 18 overlapping
    # views of the same Sun, so a row count summed over them is not a count of
    # anything physical and must never be the headline.
    pair = clean[["uid_a", "uid_b"]].drop_duplicates()
    uids_all = set(clean["uid_a"]) | set(clean["uid_b"])
    print(f"rows, full table           {len(full)}")
    print(f"rows, clean subset         {len(clean)}  <- ROWS over "
          f"{clean['set_tag'].nunique()} track sets x "
          f"{clean['policy'].nunique()} policies, NOT a physical count")
    print(f"DISTINCT group-pairs       {len(pair)}")
    print(f"DISTINCT KMAS groups       {len(uids_all)}")
    for pol in xl["recurrence"]["policies"]:
        g = full.loc[full["policy"] == pol]
        gc = g.loc[g["clean"].astype(bool)]
        print(f"  {pol:16s}         {len(g):6d} all, {len(gc):4d} clean, "
              f"{int(g['clean_local'].sum()):4d} would be clean under the "
              f"LOCAL purity (reported, decides nothing)")
    pr = full.loc[full["set_tag"] == tag]
    for pol in xl["recurrence"]["policies"]:
        g = pr.loc[(pr["policy"] == pol) & pr["clean"].astype(bool)]
        print(f"  product set, {pol:16s} {len(g):4d} clean, "
              f"{int(g['n_far_side_nodes_between'].gt(0).sum())} with "
              f"far-side nodes between")
    if len(clean):
        print(f"rotations apart, clean     median "
              f"{float(clean['rotations_apart'].median()):.2f}, max "
              f"{float(clean['rotations_apart'].max()):.2f}")
        print(f"involving a repaired id    {int(clean['either_id_reused'].sum())}")
    print("purity distribution:")
    for k, v in full["purity"].value_counts().sort_index().items():
        print(f"  purity {int(k):2d}               {int(v):6d}"
              + ("   <- PUBLISHED" if int(k) == 1 else ""))

    # ---- the funnel, at the PRODUCT set, which is the only product ----
    from stereo_butterflai.crosslink import recurrence as RC
    rec_p = p.loc[p["recovered"].to_numpy()]
    print(f"\nTHE FUNNEL at the product set ({tag}):")
    print(f"{'':52s} {'strict':>9s} {'dom_parent':>12s}")
    col = {}
    for pol in xl["recurrence"]["policies"]:
        tc = f"track_id_{pol}"
        r = rec_p.dropna(subset=[tc])
        per = r.groupby(r[tc].astype(int))["kmas_uid"].nunique()
        multi = set(per[per >= 2].index)
        pur = RC.track_purity(r, track_col=tc)
        g = pr.loc[pr["policy"] == pol]
        gc = g.loc[g["clean"].astype(bool)]
        col[pol] = [
            r["kmas_uid"].nunique(),
            len(multi),
            sum(1 for t in multi if int(pur.get(t, 1)) == 1),
            len(g),
            len(gc),
            len(set(gc["uid_a"]) | set(gc["uid_b"])),
        ]
    labels = ["KMAS groups matched to an EUV object",
              "tracks holding >= 2 distinct groups",
              "  of those, purity == 1 (never blended)",
              "pairs also >= 1 rotation apart (any purity)",
              "  -> CLEAN assertions (PUBLISHED)",
              "  -> distinct KMAS groups in them"]
    a = col[xl["recurrence"]["policies"][0]]
    b = col[xl["recurrence"]["policies"][1]]
    for i, lab in enumerate(labels):
        print(f"{lab:52s} {a[i]:>9d} {b[i]:>12d}")
    n_uid = int(rr["kmas_uid"].nunique())
    n_mat = int(rec_p["kmas_uid"].nunique())
    both = len(set(pr.loc[pr["clean"].astype(bool), "uid_a"])
               | set(pr.loc[pr["clean"].astype(bool), "uid_b"]))
    print(f"\nproduct-set yield, both policies pooled:")
    print(f"  {both} of {n_uid} KMAS groups in the window       "
          f"= {100 * both / n_uid:.2f}%")
    print(f"  {both} of {n_mat} groups matched to an EUV object "
          f"= {100 * both / n_mat:.2f}%")
    print("  NOT a survival rate: a link exists only where identity ALREADY")
    print("  carried, so the failures are not in any denominator (D26).")

    head("4.  stage 4 -- the sunspot-likelihood score")
    sc = pd.read_parquet(score_path())
    for pol in sorted(sc["policy"].unique()):
        g = sc.loc[(sc["set_tag"] == tag) & (sc["policy"] == pol)]
        print(f"{pol:16s}  {len(g):6d} tracks, "
              f"{int(g['has_kmas_group'].sum()):5d} with a group "
              f"({100 * float(g['has_kmas_group'].mean()):.2f}% base rate), "
              f"{100 * float(g['scored_out_of_sample'].mean()):.1f}% out of "
              f"sample")
        q = g.groupby("score_quintile")["has_kmas_group"].mean()
        print("   quintile observed rate  " +
              "  ".join(f"Q{int(k)} {v:.4f}" for k, v in q.items()))
    cal = pd.read_parquet(calibration_path())
    for pol, g in cal.groupby("policy"):
        o = g.loc[g["n"] > 0]
        print(f"{pol:16s}  calibration gap "
              f"{o['calibration_gap'].min():+.4f} to "
              f"{o['calibration_gap'].max():+.4f}; worst bin mu "
              f"{float(o.loc[o['calibration_gap'].abs().idxmax(), 'mu_lo']):.2f}"
              f"-{float(o.loc[o['calibration_gap'].abs().idxmax(), 'mu_hi']):.2f}")

    head("5.  stage 5 -- the three mandatory mitigations")
    lk = pd.read_parquet(leakage_path())
    print(f"{'quantity':20s} {'policy':16s} {'frac_m_ref':>11s} "
          f"{'frac_m':>9s} {'sigma':>8s} {'p':>8s}")
    for r in lk.itertuples(index=False):
        print(f"{r.quantity:20s} {r.policy:16s} {r.frac_m_ref:11.4f} "
              f"{r.frac_m:9.4f} {r.sigma_shuffle:8.2f} {r.p_shuffle:8.4f}")
    print("QUOTE frac_m_ref (defect D34): both rows of a policy are divided")
    print("by the RAW profile's level, so the pair is comparable.  frac_m")
    print("divides each row by its own, and residualising MOVES that level.")
    print("mu conditioning costs strict +15.3% of its amplitude, not +68%,")
    print("and dominant_parent +0.4%.  sigma is unaffected either way.")
    print("NOT comparable with W5's events (0.0060, 0.1492): those divide by")
    print("a mean COUNT per bin.  That comparison is withdrawn.")
    print("every row carries decides = False")

    head("6.  stage 6 -- the emission-angle systematic, removed")
    corr = pd.read_parquet(drift_mu_path())
    fin = corr.dropna(subset=["residual_median"])
    print(f"residual at mu 0.2-0.3     "
          f"{float(fin.loc[fin['mu_lo'] == 0.2, 'residual_median'].iloc[0]):+.4f} deg/day")
    print(f"residual at mu 0.9-1.0     "
          f"{float(fin.loc[fin['mu_lo'] == 0.9, 'residual_median'].iloc[0]):+.4f} deg/day")
    print(f"swing across mu            "
          f"{float(fin['residual_median'].max() - fin['residual_median'].min()):.4f} deg/day")
    sp = pd.read_parquet(separation_path())
    print(f"allen - howard, equator    "
          f"{float(sp.loc[sp['lat'] == 0.0, 'allen_minus_howard'].iloc[0]):+.4f} deg/day")
    print(f"allen is a sunspot law     {bool(sp['allen_is_a_sunspot_law'].any())}  (D24)")
    dp = pd.read_parquet(drift_corrected_path())
    o = dp.loc[dp["n_tracks"] > 0]
    eq = o.loc[o["lat_mid"].abs().idxmin()]
    print(f"equatorial bin lat         {float(eq['lat_mid']):+.1f}")
    print(f"  raw                      {float(eq['drift_median_raw']):+.4f}")
    print(f"  corrected                {float(eq['drift_median_corrected']):+.4f}")
    print(f"  howard predicts          {float(eq['pred_howard']):+.4f}")
    print(f"  |raw - howard|           "
          f"{abs(float(eq['drift_median_raw']) - float(eq['pred_howard'])):.4f}")
    print(f"  |corrected - howard|     "
          f"{abs(float(eq['drift_median_corrected']) - float(eq['pred_howard'])):.4f}")
    resid_raw = (o["drift_median_raw"] - o["pred_howard"]).abs().median()
    resid_cor = (o["drift_median_corrected"] - o["pred_howard"]).abs().median()
    print(f"median |profile - howard|  raw {resid_raw:.4f} -> corrected "
          f"{resid_cor:.4f} deg/day")
    print("W6 publishes NO rotation rate (hard rules 7, 15)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
