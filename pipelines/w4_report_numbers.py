#!/usr/bin/env python
"""Every number in the W4 report, printed from the products themselves.

The W3b report carried six numbers no script printed, and `verify_w3.py`
check 9 caught them.  This script is the other half of that arrangement for
W4: if a number is bolded in `docs/results/w4-detection.md`, it is printed
here or by `verify_w4.py`, and `verify_w4.py` check 13 fails if it is not.

    python pipelines/w4_report_numbers.py
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai.config import (DETECT_SECTIONS, GEOMETRY_SECTIONS,    # noqa: E402
                                      INGEST_SECTIONS, PHOTOMETRY_SECTIONS,
                                      PHOTOMETRY_Q_SECTIONS, load_config,
                                      section_hash)
from stereo_butterflai.crosslink import benchmark as bm, kmas_reference as kr  # noqa: E402
from stereo_butterflai.runstate import read_ledger                           # noqa: E402

from _w3_common import (cube_path, photometry_dir, science_frames,
                        work_hash_q)                           # noqa: E402
from _w4_common import (all_cells, catalog_dir, detect_dir, is_licensed,      # noqa: E402
                        kmas_csv_path, object_shard_dir, primary_cell,
                        promoted_primary_cell, tracking_catalogue,
                        work_hash_promoted, work_hash_upgrade,
                        work_hash_w4)

ROOT = Path(__file__).resolve().parent.parent
LOGS = ROOT / "output" / "logs"


def head(n: int, title: str) -> None:
    print(f"\n{'=' * 72}\n{n}. {title}\n{'=' * 72}")


def wall_from_log(pattern: str) -> str:
    """Wall time as the run itself recorded it -- a log line, not a product.

    Reported because hard rule 9 is about resumption, not speed, and a wall
    time that comes from a log is honestly labelled as such.
    """
    hits = sorted(LOGS.glob(pattern))
    if not hits:
        return "no log"
    for line in reversed(hits[-1].read_text().splitlines()):
        m = re.search(r"complete -- (\d+) done.*?(\d+)s$", line)
        if m:
            return f"{m.group(2)}s wall, {m.group(1)} items ({hits[-1].name})"
    return f"no completion line in {hits[-1].name}"


def wedge_fill(cfg) -> list[str]:
    """How much of each one-observer wedge the compositor filled, and how brightly.

    Measured on the RAW frame: the conditioned field has already had the
    no-data question answered upstream, so asking it there would measure the
    answer rather than the defect (D16).
    """
    from stereo_butterflai.detect import qc
    from stereo_butterflai.io import store
    from stereo_butterflai.photometry import condition
    from condition_cube import observer_wide, states_of

    raw = store.open_cube(cube_path())
    wide, sci = observer_wide(), science_frames()
    floor = float(cfg.preregistered.low_signal_floor)
    out = []
    for _, r in sci[sci.one_observer].iterrows():
        j = int(r.frame_index)
        st = states_of(wide[wide.t_obs == r.t_obs].iloc[0])
        f = raw.euv304.isel(time=j).values
        _mu, _w, info = condition.frame_geometry(
            st, f, one_observer=True, rule=cfg.preregistered.winner_rule)
        m = np.broadcast_to(np.asarray(qc.wedge_mask(
            st, missing=info["missing"],
            cutoff_deg=info["cutoff_deg"])), f.shape)
        inside, outside = f[m], f[~m]
        above = float(np.mean(np.nan_to_num(inside, nan=-1.0) >= floor))
        p90i = float(np.percentile(inside[np.isfinite(inside)], 90))
        p90o = float(np.percentile(outside[np.isfinite(outside)], 90))
        out.append(f"{str(r.t_obs)[:10]}  {100*above:5.1f}% of the wedge above "
                   f"floor = {100*m.sum()*above/f.size:5.2f}% of the map;  "
                   f"p90 {p90i:6.1f} DN/s inside against {p90o:6.1f} outside")
    return out


def main() -> int:
    cfg = load_config()
    raw = cfg.raw

    # ---------------------------------------------------------------- 1
    head(1, "the hashes: what W4 made stale, and what it did not")
    for name, secs in [("ingest", INGEST_SECTIONS), ("geometry", GEOMETRY_SECTIONS),
                       ("photometry", PHOTOMETRY_SECTIONS),
                       ("photometry_q", PHOTOMETRY_Q_SECTIONS),
                       ("detect", DETECT_SECTIONS)]:
        print(f"  {name:14s} {section_hash(raw, secs)[:8]}")
    print(f"\n  the cube stage keys on {work_hash_q()[:8]} (photometry_q), not "
          f"on {work_hash_w4()[:8]} (detect):")
    print("  it materialises conditioned_frame_q and reads nothing in `detect:`")

    whash, chash = work_hash_w4(), work_hash_q()
    for label, led, h in [
            ("condq_parity", detect_dir() / ".condq_parity_done.jsonl", chash),
            ("condq_all", detect_dir() / ".condq_all_done.jsonl", chash),
            ("detect_parity", detect_dir() / ".detect_parity_done.jsonl", whash),
            ("kmas_parity", detect_dir() / ".kmas_parity_done.jsonl", whash)]:
        n = len(read_ledger(led, h)) if led.exists() else 0
        tot = len(led.read_text().splitlines()) if led.exists() else 0
        print(f"  {label:14s} {n:5d} frames current  ({tot} ledger rows, "
              f"hash {h[:8]})")

    # ---------------------------------------------------------------- 2
    head(2, "detection: what stage 2 produced")
    cat = catalog_dir() / "detections_w4_parity.parquet"
    if not cat.exists():
        print("  the catalogue is not built")
        return 1
    d = pd.read_parquet(cat)
    nfr = d["frame_index"].nunique()
    print(f"  {len(d)} object rows over {nfr} frames and {len(all_cells())} cells")
    print(f"  {len(list(object_shard_dir().glob('obj_parity_*.parquet')))} shards")
    print(f"  {d['rotation'].nunique()} Carrington rotations, "
          f"{d['rotation'].min()}..{d['rotation'].max()}")
    print(f"  {wall_from_log('w4_detect_parity_*.log')}")

    print("\n  per cell:")
    print(f"  {'cell':>18s} {'licensed':>9s} {'N':>8s} {'per frame':>10s} "
          f"{'med area':>9s} {'p90 area':>9s} {'eps-flat':>9s} {'|lat| p90':>10s}")
    for (r, f), g in d.groupby(["rung", "min_area_deg2"]):
        print(f"  {r}x/{f:5.0f}deg2 {str(is_licensed(r, f)):>13s} "
              f"{len(g):8d} {len(g)/nfr:10.1f} "
              f"{g['area_deg2'].median():9.1f} {g['area_deg2'].quantile(.9):9.1f} "
              f"{100*g['eps_extrapolated_frac'].mean():8.2f}% "
              f"{g['lat'].abs().quantile(.9):10.1f}")

    # ---------------------------------------------------------------- 3
    head(3, "the primary cell, and the wrap measurement")
    pr, pf = primary_cell()["rung"], primary_cell()["min_area_deg2"]
    p = d[d["primary"]]
    print(f"  primary cell {pr}x / {pf} deg2, baseline detector, parity epsilon")
    print(f"  {len(p)} objects, {len(p)/nfr:.1f} per frame "
          f"(median {int(p.groupby('frame_index').size().median())})")
    print(f"  median area {p['area_deg2'].median():.1f} deg2, "
          f"p90 {p['area_deg2'].quantile(.9):.1f} deg2")
    print(f"  |lat| p90 {p['lat'].abs().quantile(.9):.1f} deg, "
          f"max {p['lat'].abs().max():.1f} deg")
    nstr = int(p["straddles_seam"].sum())
    print(f"\n  {nstr} objects straddle Carrington 0/360 "
          f"({100*nstr/len(p):.2f}%)")
    print("  these are the objects constant padding would SPLIT IN TWO.")
    print("  OUTLINE section 4: longitude wrap-around is unaddressed across the")
    print("  entire literature, so circular padding here is a small, genuine")
    print("  contribution -- and this is its size.")
    allstr = int(d["straddles_seam"].sum())
    print(f"  over all six cells: {allstr} of {len(d)} ({100*allstr/len(d):.2f}%)")
    print("\n  the fraction rises WITH the area floor, not against it:")
    for (r, f), g in d.groupby(["rung", "min_area_deg2"]):
        print(f"    {r}x/{f:5.0f}deg2  {100*g['straddles_seam'].mean():6.2f}% "
              f"straddle;  median area {g['area_deg2'].median():7.1f} deg2, "
              f"straddlers {g.loc[g['straddles_seam'], 'area_deg2'].median():7.1f}")
    print("  a higher floor keeps only the larger objects, and larger objects")
    print("  span more longitude, so more of them cross any given meridian.")
    print(f"  primary cell: straddler median area "
          f"{p.loc[p['straddles_seam'], 'area_deg2'].median():.1f} deg2 against "
          f"{p.loc[~p['straddles_seam'], 'area_deg2'].median():.1f} for the rest;")
    print(f"  mean longitude extent "
          f"{p.loc[p['straddles_seam'], 'lon_extent_deg'].mean():.1f} deg against "
          f"{p.loc[~p['straddles_seam'], 'lon_extent_deg'].mean():.1f}")

    # ---------------------------------------------------------------- 4
    head(4, "thresholds and QC: measured per frame, never assumed")
    led = detect_dir() / ".detect_parity_done.jsonl"
    rows = pd.DataFrame(list(read_ledger(led, whash).values()))
    lv = rows["level_primary"].astype(float)
    print(f"  per-frame threshold on the conditioned field at {pr}x:")
    print(f"    median {lv.median():.3f}, range {lv.min():.3f}-{lv.max():.3f}")
    print(f"    implied band median {lv.median()/pr:.4f} -- NOT 1.0 (defect D17)")
    print("    epsilon is normalised at disk centre, not at the band median, so")
    print("    the pre-registered POLICY transfers but the number does not.")

    flags: dict[str, int] = {}
    for _, r in rows.iterrows():
        for fl in (r.get("qc_flags") or []):
            flags[fl] = flags.get(fl, 0) + 1
    nflag = int(sum(1 for _, r in rows.iterrows() if (r.get("qc_flags") or [])))
    print(f"\n  {nflag} of {len(rows)} frames carry a QC flag "
          f"(flagged and kept, NEVER dropped)")
    for k, v in sorted(flags.items(), key=lambda x: -x[1]):
        print(f"    {k:24s} {v}")

    wedge = rows[rows["wedge_finite_masked"].astype(float) > 0]
    print(f"\n  the one-observer wedge, masked with each frame's OWN cutoff:")
    for _, r in wedge.iterrows():
        print(f"    {str(r['t_obs'])[:10]}  {int(r['wedge_finite_masked'])} "
              f"FINITE pixels removed from a region no observer imaged")
    print("  finite, not NaN: defect D15 again, and the reason the mask exists.")
    print("\n  but the three frames are NOT alike -- how much of each wedge")
    print("  the COMPOSITOR filled with above-floor values, on the raw frame:")
    for line in wedge_fill(cfg):
        print(f"    {line}")
    print("  W1 measured that trusting such pixels set those frames' thresholds")
    print("  25-34% too low.  Masking costs at most a thin rim on 3 of 2446.")

    # ---------------------------------------------------------------- 5
    head(5, "the sensitivity report: all five licensed cells, plus the excluded")
    print("  The primary is fixed in config BEFORE these are looked at, so the")
    print("  report cannot quietly quote the flattering one.\n")
    print(f"  {'cell':>18s} {'licensed':>9s} {'N':>8s} {'per frame':>10s} "
          f"{'per rotation':>13s}")
    for (r, f), g in d.groupby(["rung", "min_area_deg2"]):
        print(f"  {r}x/{f:5.0f}deg2 {str(is_licensed(r, f)):>13s} "
              f"{len(g):8d} {len(g)/nfr:10.1f} "
              f"{len(g)/g['rotation'].nunique():13.0f}")

    # ---------------------------------------------------------------- 6
    head(6, "KMAS: near-side RECALL, and only recall")
    csv = kmas_csv_path()
    sci = science_frames()
    km = kr.load(csv, t_start=sci.t_obs.min(), t_end=sci.t_obs.max())
    st = kr.describe(km)
    print(f"  reference {csv.name}")
    print(f"    sha256 {kr.sha256(csv)[:16]}")
    print(f"    {st['group_days']} group-days, {st['unique_groups']} groups, "
          f"{st['distinct_days']} days over the frame span")
    print(f"    {st['mean_groups_per_day']:.2f} groups/day mean, "
          f"{st['median_groups_per_day']:.0f} median, "
          f"{st['max_groups_per_day']} max")
    print(f"    latitudes {st['lat_min']:.1f} .. {st['lat_max']:.1f}")
    print(f"    defect D6: {st['ids_spanning_over_a_rotation']} of "
          f"{st['unique_groups']} ids span more than one rotation "
          f"({100*km['group_id'].isin(km.groupby('group_id')['t_obs'].agg(lambda x: x.max()-x.min()).pipe(lambda s: s[s > pd.Timedelta(days=27.2753)]).index).mean():.2f}% "
          f"of group-days; sibling repo F2 quotes 1.30%)")

    bench = catalog_dir() / "kmas_benchmark_parity.parquet"
    if not bench.exists():
        print("\n  the benchmark has not been run")
        return 0
    b = pd.read_parquet(bench)
    pb = b[(b["rung"] == pr) & (b["min_area_deg2"] == pf)]
    print(f"\n  {len(b)} (group-day, cell) verdicts over "
          f"{b['frame_index'].nunique()} frames")
    print(f"  {wall_from_log('w4_benchmark_kmas_parity_*.log')}")

    print("\n  recall by cell -- RECALL ONLY; no precision number exists here:")
    print(f"  {'cell':>18s} {'licensed':>9s} {'n':>7s} {'recovered':>10s} {'recall':>8s}")
    for (r, f), g in b.groupby(["rung", "min_area_deg2"]):
        print(f"  {r}x/{f:5.0f}deg2 {str(is_licensed(r, f)):>13s} {len(g):7d} "
              f"{int(g['recovered'].sum()):10d} {g['recovered'].mean():8.4f}")

    print("\n  primary cell, recall against emission angle to the WINNING "
          "observer:")
    summ = bm.summarise(pb, by="mu_to_winner",
                        bins=np.array([0.0, 0.2, 0.4, 0.6, 0.8, 1.0]))
    for _, s in summ.iterrows():
        if s["n"]:
            print(f"    mu {str(s['bin']):16s} n={int(s['n']):5d}  "
                  f"recall {s['recall']:.4f} +/- {s['recall_err']:.4f}")
    lo, hi = summ.loc[summ["n"] > 0, "recall"].min(), summ.loc[summ["n"] > 0, "recall"].max()
    print(f"    span {lo:.4f}..{hi:.4f} -- nearly FLAT, which is what W9's")
    print( "    selection function needs to know.  Recall is never reported")
    print( "    against longitude: the near side rotates at exactly the")
    print( "    Carrington rate, hazard H1's period, so that axis is")
    print( "    confounded by construction.")

    mult = pb.loc[pb["recovered"], "groups_in_object"]
    print(f"\n  multiplicity: {float((mult > 1).mean()):.4f} of recovered groups "
          f"share their EUV object with another (max {int(mult.max())})")
    print("  recorded, not collapsed: OUTLINE section 6 calls it a measurement")
    print("  in its own right.")

    gpf = len(pb) / pb["t_obs"].nunique()
    opf = len(p) / nfr
    print(f"\n  {opf:.1f} EUV objects/frame against {gpf:.2f} sunspot "
          f"groups/frame = {opf/gpf:.2f} : 1")
    print("  THIS IS NOT A FALSE-POSITIVE RATE.  EUV 304 A regions include")
    print("  spotless plage, so a detection with no KMAS group is not a false")
    print("  positive.  The published excess is 2-5x (SPoCA 190 EUV vs 37")
    print("  NOAA; 51% of 6063 SMARP regions carry no NOAA number).")

    nb = int(bm.assign_to_frames(km, sci, window_h=12.0)
             .attrs.get("unbenchmarkable_group_days", 0))
    print(f"\n  {nb} group-days fall outside every +/-12 h window "
          f"({100*nb/st['group_days']:.1f}%) -- a coverage property, not a")
    print("  detection failure, and counted separately so the two cannot be")
    print("  conflated.")

    # ---------------------------------------------------------------- 7
    head(7, "stage 5: the gated upgrade, and its promotion")
    gpath = detect_dir() / "upgrade_gate.parquet"
    rpath = detect_dir() / "upgrade_recovery.parquet"
    spath = detect_dir() / "upgrade_frame_stats.parquet"
    if not (gpath.exists() and rpath.exists() and spath.exists()):
        print("  stage 5 has not written its tables")
    else:
        from stereo_butterflai.detect import adaptive    # noqa: PLC0415
        up = cfg.preregistered.detection["upgrade"]
        gm = float(cfg.preregistered.gate_max_sigma)
        rmin = float(cfg.preregistered.second_attempt["signal_recovery_min"])
        g = pd.read_parquet(gpath)
        rr = pd.read_parquet(rpath)
        st = pd.read_parquet(spath)
        st["t_obs"] = pd.to_datetime(st["t_obs"], utc=True)

        print(f"  model {up['model']}, k ladder {list(up['k_ladder'])}, "
              f"stat band |lat| <= {up['stat_band_deg']:.0f} deg")
        print(f"  promote_if: {up['promote_if']}")
        print(f"  gate_max_sigma {gm} (UNCHANGED), signal_recovery_min {rmin}")
        print(f"  the published k for 304 A is 3 (arXiv:2609.00225 IV.1); "
              f"2.5 and 3.5 bracket it")
        print(f"  the published area floor ~120 MSH = "
              f"{adaptive.msh_to_deg2(120):.2f} deg2, BELOW both of ours "
              f"{sorted(cfg.preregistered.min_area_deg2)}")
        print(f"  {len(st)} frames")
        print(f"  {wall_from_log('w4_upgrade_*.log')}")
        shards = sorted((detect_dir() / "upg_shards").glob("upg_*.parquet"))
        nshard = sum(len(pd.read_parquet(f, columns=["k"])) for f in shards)
        print(f"  {nshard} detections in {len(shards)} shards -- 4 fields "
              f"(conditioned_q, raw, and each with the signal injected) "
              f"x 3 k x 2 moment policies")
        print(f"  of which {int(g.n_detections.sum())} are scored by the gate "
              f"(the 2 un-injected fields)")
        print(f"  section hashes: baseline detect {work_hash_w4()[:8]}, "
              f"upgrade {work_hash_upgrade()[:8]}, "
              f"promoted {work_hash_promoted()[:8]} -- three distinct keys, "
              f"so no product stales another")

        print("\n  --- the gate, PRE-REGISTERED (plain) moments ---")
        print(f"  {'variant':15s} {'k':>5s} {'area':>5s} {'N':>8s} "
              f"{'m3 frac':>8s} {'sigma_P':>8s} {'sigma_E':>8s}  verdict")
        for _, r in g[g.policy == "plain"].iterrows():
            print(f"  {r.variant:15s} {r.k:5.1f} {r.min_area:5.0f} "
                  f"{int(r.n_detections):8d} {r.frac_m*100:7.2f}% "
                  f"{r.sigma_poisson:8.2f} {r.sigma_empirical:8.2f}  "
                  f"{'PASS' if r.sigma_poisson <= gm else 'FAIL'}")
        gp = g[(g.variant == "conditioned_q") & (g.policy == "plain")]
        gc = g[(g.variant == "conditioned_q") & (g.policy == "clipped")]
        rp = rr[(rr.variant == "conditioned_q") & (rr.policy == "plain")]
        rc = rr[(rr.variant == "conditioned_q") & (rr.policy == "clipped")]
        n_pass = int((gp.sigma_poisson <= gm).sum())
        print(f"\n  gate     {n_pass} of {len(gp)} cells "
              f"(best {gp.sigma_poisson.min():.2f}, "
              f"worst {gp.sigma_poisson.max():.2f})")
        print(f"  recovery {int((rp.recovered_vs_raw >= rmin).sum())} of "
              f"{len(rp)} cells, range {rp.recovered_vs_raw.min():.2f} to "
              f"{rp.recovered_vs_raw.max():.2f}")
        print(f"  DIAGNOSTIC, the published iterative sigma-clip (D24): "
              f"gate {int((gc.sigma_poisson <= gm).sum())} of {len(gc)}, "
              f"recovery {int((rc.recovered_vs_raw >= rmin).sum())} of "
              f"{len(rc)}")
        print("  It is reported and NEVER substituted: the pre-registration")
        print("  names plain moments, so plain moments decide.")

        base = photometry_dir() / "h1q_gate.parquet"
        if base.exists():
            b = pd.read_parquet(base)
            b = b[(b.variant == "conditioned_q") & (b.split == "all")]
            bp_row = b[(b.rung == float(primary_cell()["rung"])) &
                       (b.min_area ==
                        float(primary_cell()["min_area_deg2"]))].iloc[0]
            print(f"\n  baseline, for comparison: "
                  f"{int(b.passes.sum())} of {len(b)} cells "
                  f"(W3b's own h1q_gate.parquet); its primary cell "
                  f"frac_m {bp_row.frac_m*100:.2f}%, sigma "
                  f"{bp_row.sigma_poisson:.2f}")

            # --- WHERE THE MARGIN CAME FROM, decomposed ---
            # sigma = amp_m / sqrt(mean_bin) and amp_m = frac_m * mean_bin,
            # so sigma = frac_m * sqrt(N / n_bins) EXACTLY.  Detecting fewer
            # objects therefore lowers sigma mechanically, and a promotion
            # argued on sigma alone would be arguing for a smaller catalogue.
            print("\n  --- where the margin came from: sigma = frac_m * "
                  "sqrt(N / n_bins) ---")
            print(f"  {'baseline cell':>14s} {'adaptive cell':>14s} "
                  f"{'N ratio':>8s} {'sqrt(N)':>8s} {'frac_m':>8s} "
                  f"{'net':>8s}")
            prim_b = (float(primary_cell()["rung"]),
                      float(primary_cell()["min_area_deg2"]))
            prim_a = (float(promoted_primary_cell()["rung"]),
                      float(promoted_primary_cell()["min_area_deg2"]))
            pairs = [(prim_b, prim_a)]
            # and the worst baseline cell against the matching adaptive one,
            # so the comparison is not only the flattering pair
            wb = b.loc[b.sigma_poisson.idxmax()]
            pairs.append(((float(wb.rung), float(wb.min_area)),
                          (prim_a[0], float(wb.min_area))))
            for (br, bf), (ak, af) in pairs:
                rb = b[(b.rung == br) & (b.min_area == bf)].iloc[0]
                ra = gp[(gp.k == ak) & (gp.min_area == af)].iloc[0]
                nr = float(ra.n_detections) / float(rb.n_detections)
                fr = float(ra.frac_m) / float(rb.frac_m)
                print(f"  {br:9.1f}x/{bf:3.0f} {ak:10.1f}k/{af:3.0f} "
                      f"{nr:8.3f} {nr**0.5:8.3f} {fr:8.3f} "
                      f"{float(ra.sigma_poisson)/float(rb.sigma_poisson):8.3f}")
            print("  Both factors move the same way, and the sqrt(N) one is")
            print("  NOT evidence about the systematic.  The promotion rests")
            print("  on frac_m -- the observer-locked share itself -- and on")
            print("  recovery 6 of 6, which a smaller catalogue cannot fake:")
            print("  deleting objects lowers the injected signal too.")

        man = json.loads((detect_dir() / "upgrade.manifest.json").read_text())
        print(f"\n  VERDICT: {man['params']['verdict']}")

        print("\n  --- sigma drift: what a width-based threshold imports ---")
        yr = (st.t_obs - st.t_obs.min()).dt.total_seconds() / (365.25*86400.0)
        span = float(yr.max())
        for col, lab in (("sigma_field", "sigma_field"),
                         ("mu_field", "mu_field   "),
                         ("quiet_sun", "quiet_sun  ")):
            v = st[col].to_numpy(dtype=float)
            sl = float(np.polyfit(yr, v, 1)[0])
            print(f"  {lab}  median {np.median(v):8.4f}  "
                  f"trend {sl:+9.4f}/yr  "
                  f"{sl*span/float(np.mean(v))*100:+6.1f}% over {span:.2f} yr")
        print(f"  level(k=3)   median {st.level_k3.median():.4f}, range "
              f"{st.level_k3.min():.4f}-{st.level_k3.max():.4f}, against a "
              f"baseline primary threshold near 1.77")
        print(f"  sigma_clipped / sigma_field (median) "
              f"{st.sigma_clipped.median()/st.sigma_field.median():.3f} -- "
              f"the plain sd counts the active regions the threshold is")
        print(f"  trying to isolate, which is why the published rule clips.")
        print(f"  the clip rejects a median "
              f"{st.n_clipped.median()/st.n_band.median()*100:.2f}% of the band")

        # --- does the threshold move WITH activity?  The baseline's does not.
        # A width-based threshold rises when active regions widen the
        # distribution, so the detector gets stricter exactly when the Sun is
        # busiest.  That is a selection function W9 has to know about.
        act = d[d["primary"]].groupby("frame_index").size()
        led_b = detect_dir() / ".detect_parity_done.jsonl"
        lb = pd.DataFrame(list(read_ledger(led_b, whash).values()))
        lb = lb.set_index("frame_index")["level_primary"].astype(float)
        j = st.set_index("frame_index").join(act.rename("nobj")).dropna(
            subset=["nobj"])
        q1, q3 = j.nobj.quantile(1/3), j.nobj.quantile(2/3)
        quiet, busy = j[j.nobj <= q1], j[j.nobj >= q3]
        print("\n  --- is the threshold activity-dependent?  the baseline's "
              "is not ---")
        print(f"  adaptive level(k=3)  quiet third {quiet.level_k3.median():.3f}"
              f"  active third {busy.level_k3.median():.3f}  "
              f"{(busy.level_k3.median()/quiet.level_k3.median()-1)*100:+.1f}%")
        lq = lb.reindex(quiet.index).dropna()
        lbz = lb.reindex(busy.index).dropna()
        print(f"  baseline rung 1.9x    quiet third {lq.median():.4f}"
              f"  active third {lbz.median():.4f}  "
              f"{(lbz.median()/lq.median()-1)*100:+.1f}%")
        print("  The adaptive threshold tightens as the Sun gets busy, because")
        print("  sigma counts the regions the threshold is trying to isolate.")
        print("  It is a real selection effect, measured and carried to W9,")
        print("  not a reason the gate passed: the gate is scored in the")
        print("  CARRINGTON frame and activity is not Carrington-locked.")

    # ---------------------------------------------------------------- 8
    head(8, "the promoted catalogue: what the PROMOTE verdict produced")
    from build_catalogue import catalogue_path                 # noqa: PLC0415
    base_p = catalogue_path("parity", "baseline")
    adap_p = catalogue_path("parity", "adaptive")
    if not adap_p.exists():
        print("  not built yet")
    else:
        a = pd.read_parquet(adap_p)
        b = pd.read_parquet(base_p)
        print(f"  {adap_p.name}")
        print(f"  {wall_from_log('w4_promote_*.log')}")
        print(f"  {len(a)} detections over {a['frame_index'].nunique()} "
              f"frames and {a['rotation'].nunique()} Carrington rotations")
        print(f"  the BASELINE catalogue is kept, not overwritten: "
              f"{base_p.name}, {len(b)} rows")
        print("  keep_baseline_catalogue is validated true in config, because")
        print("  the baseline catalogue is the evidence behind the gate")
        print("  transfer that licensed this promotion.\n")
        nfa = a["frame_index"].nunique()
        print(f"  {'cell':>18s} {'licensed':>9s} {'N':>8s} {'per frame':>10s} "
              f"{'med area':>9s} {'p90 area':>9s} {'eps-flat':>9s}")
        for (r, f), g in a.groupby(["rung", "min_area_deg2"]):
            print(f"  k={r}/{f:5.0f}deg2 {str(bool(g['licensed'].all())):>13s} "
                  f"{len(g):8d} {len(g)/nfa:10.1f} "
                  f"{g['area_deg2'].median():9.1f} "
                  f"{g['area_deg2'].quantile(.9):9.1f} "
                  f"{100*g['eps_extrapolated_frac'].mean():8.2f}%")
        pp = a[a["primary"]]
        pk = promoted_primary_cell()
        print(f"\n  primary cell k = {pk['rung']} / {pk['min_area_deg2']} "
              f"deg2, ADAPTIVE detector, parity epsilon")
        print(f"  {len(pp)} objects, {len(pp)/nfa:.1f} per frame, "
              f"median area {pp['area_deg2'].median():.1f} deg2, "
              f"p90 {pp['area_deg2'].quantile(.9):.1f}")
        print(f"  |lat| p90 {pp['lat'].abs().quantile(.9):.1f} deg")
        nsa = int(pp["straddles_seam"].sum())
        print(f"  {nsa} straddle Carrington 0/360 ({100*nsa/len(pp):.2f}%)")
        bp = d[d["primary"]]
        print(f"\n  against the baseline primary ({len(bp)} objects, "
              f"{len(bp)/nfr:.1f}/frame): the adaptive primary is "
              f"{len(pp)/len(bp):.3f} of it.")
        print("  FEWER objects is not a better catalogue and is not why it was")
        print("  promoted: sigma = frac_m * sqrt(N / n_bins), so N alone moves")
        print("  the gate.  The decomposition is printed above in section 7.")

        # --- KMAS recall for the PROMOTED detector.  Measured, not inherited.
        kb = catalog_dir() / "kmas_benchmark_adaptive_parity.parquet"
        kbb = catalog_dir() / "kmas_benchmark_parity.parquet"
        if kb.exists():
            kt = pd.read_parquet(kb)
            print("\n  --- KMAS near-side recall for the PROMOTED detector ---")
            print("  RECALL ONLY, and it selects nothing: the promoted primary")
            print("  was fixed by stage 5's gate before this number existed.")
            print(f"  {'cell':>18s} {'n':>7s} {'recovered':>10s} {'recall':>8s}")
            for (r, f), gg in kt.groupby(["rung", "min_area_deg2"]):
                print(f"  k={r}/{f:5.0f}deg2 {len(gg):7d} "
                      f"{int(gg.recovered.sum()):10d} "
                      f"{gg.recovered.mean():8.4f}")
            kp = kt[(kt.rung == pk["rung"]) &
                    (kt.min_area_deg2 == pk["min_area_deg2"])]
            print(f"\n  primary cell recall {kp.recovered.mean():.4f} over "
                  f"{len(kp)} group-days")
            summ = bm.summarise(kp, by="mu_to_winner",
                                bins=np.array([0.0, .2, .4, .6, .8, 1.0]))
            lo, hi = 1.0, 0.0
            for _, r2 in summ.iterrows():
                if r2["n"]:
                    lo, hi = min(lo, r2["recall"]), max(hi, r2["recall"])
                    print(f"    mu in {str(r2['bin']):16s} "
                          f"n={int(r2['n']):5d}  recall {r2['recall']:.4f} "
                          f"+/- {r2['recall_err']:.4f}")
            print(f"    span {lo:.4f}..{hi:.4f}")
            mlt = kp.loc[kp.recovered, "groups_in_object"]
            print(f"  multiplicity {float((mlt > 1).mean()):.4f} of recovered "
                  f"groups share their EUV object (max {int(mlt.max())})")
            if kbb.exists():
                kbt = pd.read_parquet(kbb)
                bprim = kbt[(kbt.rung == float(primary_cell()["rung"])) &
                            (kbt.min_area_deg2 ==
                             float(primary_cell()["min_area_deg2"]))]
                print(f"\n  the baseline primary measured "
                      f"{bprim.recovered.mean():.4f} on the SAME group-days.")
                print("  The curves are different numbers for different")
                print("  detectors.  W9 may not pair one catalogue's")
                print("  completeness with the other's objects, which is why")
                print("  this table exists rather than being inherited.")
        else:
            print("\n  KMAS recall for the promoted detector: not run yet")

    # ---------------------------------------------------------------- 9
    head(9, "the PI decision: which catalogue W5 tracks")
    trk = cfg.preregistered.tracking
    promo = cfg.preregistered.promotion
    if not trk:
        print("  unset -- W5 has no licensed catalogue to track")
    else:
        print(f"  decided {trk['decided']}: W5 tracks the "
              f"{trk['detector'].upper()} catalogue, "
              f"{trk['rung']}x / {trk['min_area_deg2']} deg2, "
              f"{trk['eps_split']} epsilon")
        print(f"  file {tracking_catalogue().name}")
        print(f"  reason: {trk['reason']}")
        print(f"  revokes_promotion: {trk['revokes_promotion']} -- the "
              f"promotion still reads promoted={promo['promoted']}, "
              f"detector={promo['primary']['detector']}")
        print()
        print("  the two properties that decided it, side by side:")
        print(f"  {'':34s} {'baseline':>12s} {'promoted':>12s}")
        kb = catalog_dir() / "kmas_benchmark_parity.parquet"
        ka = catalog_dir() / "kmas_benchmark_adaptive_parity.parquet"
        bpc, ppc = primary_cell(), promoted_primary_cell()
        if kb.exists() and ka.exists():
            tb, ta = pd.read_parquet(kb), pd.read_parquet(ka)
            rb = tb[(tb.rung == float(bpc["rung"]))
                    & (tb.min_area_deg2 == float(bpc["min_area_deg2"]))]
            ra = ta[(ta.rung == float(ppc["rung"]))
                    & (ta.min_area_deg2 == float(ppc["min_area_deg2"]))]
            print(f"  {'near-side completeness':34s} "
                  f"{rb.recovered.mean():12.4f} {ra.recovered.mean():12.4f}")
        gb = photometry_dir() / "h1q_gate.parquet"
        gu = detect_dir() / "upgrade_gate.parquet"
        if gb.exists() and gu.exists():
            b2 = pd.read_parquet(gb)
            b2 = b2[(b2.variant == "conditioned_q") & (b2.split == "all")]
            a2 = pd.read_parquet(gu)
            a2 = a2[(a2.variant == "conditioned_q") & (a2.policy == "plain")]
            rb2 = b2[(b2.rung == float(bpc["rung"]))
                     & (b2.min_area == float(bpc["min_area_deg2"]))].iloc[0]
            ra2 = a2[(a2.k == float(ppc["rung"]))
                     & (a2.min_area == float(ppc["min_area_deg2"]))].iloc[0]
            print(f"  {'observer-locked share (frac_m)':34s} "
                  f"{rb2.frac_m*100:11.2f}% {ra2.frac_m*100:11.2f}%")
            print(f"  {'gate cells passed':34s} "
                  f"{int(b2.passes.sum()):9d} of 6 "
                  f"{int((a2.sigma_poisson <= 1.0).sum()):9d} of 6")
        print()
        print("  WHY THIS IS NOT HARD RULE 8 / DECISION D4 BEING BROKEN:")
        print("  1. No cell moved.  Both primaries sit where their own")
        print("     pre-registered rules put them; this names one of two")
        print("     catalogues that already exist.")
        print("  2. It moves TOWARD the larger measured systematic.  A choice")
        print("     that makes Headline B harder cannot manufacture a")
        print("     Headline B detection.")
        print("  3. The W3b gate was measured on this catalogue VERBATIM, so")
        print("     tracking it needs no new gate argument.")
        print("  SCOPE: W5's tracks.  Which catalogue W9's longitude")
        print("  statistic runs on is NOT decided here and stays open.")

    # ---------------------------------------------------------------- 10
    head(10, "provenance")
    for m in sorted((detect_dir()).glob("*.manifest.json")) + \
            sorted(catalog_dir().glob("*.manifest.json")):
        j = json.loads(m.read_text())
        print(f"  {m.name:34s} config {j['config_hash'][:8]}  "
              f"git {j['git']['commit'][:8]}{'  DIRTY' if j['git']['dirty'] else ''}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
