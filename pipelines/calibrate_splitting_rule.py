#!/usr/bin/env python
"""Derive the splitting threshold from the CONTROL, and nothing else.

The pre-registration is [docs/plans/splitting_rule.md]; the constants are
`preregistered.splitting` in `config/project.yaml`, where `threshold_pct`
was **null** when this script was written.  This stage computes it.

WHAT IT MAY READ.  The different-envelope control's saddle depths, matched
on separation and mu, and the co-envelope pairs' own geometry.  **It may
not read a sunspot-agreement statistic, and it does not compute one.**
KMAS is near-side only and the near side rotates at hazard H1's period, so
a threshold tuned on agreement would write an m = 3 term into the object
definition Headline B exists to measure (hard rule 8, PI decision D4).
`config._validate` refuses a config that licenses it.

WHAT IT REFUSES TO DO.  If the transfer check (section 3) or the mu check
(section 4) fails, **no threshold is written**.  A calibrated number whose
deployed form is a different statistic, or whose value depends on where the
observer was, is worse than no number: it looks like a pre-registration and
is not one.

THE THRESHOLD IS NOT ADOPTED BY RUNNING THIS.  A passing calibration is a
licence to MEASURE -- to apply the rule, re-run the W3b gate and re-measure
KMAS recall.  Adoption is `preregistered.splitting.adoption.decided_by: PI`.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from stereo_butterflai.config import load_config                  # noqa: E402

from _w6b_common import probe_dir                                 # noqa: E402

SPATIAL = "pairs_spatial.parquet"
CONTROLS = "pairs_controls.parquet"
MAXIMA = "maxima_pairs.parquet"
OUT = "splitting_calibration.parquet"
MANIFEST = "splitting_calibration.json"


# ----------------------------------------------------------- the matching
def matched_control(sig: pd.DataFrame, de: pd.DataFrame, *,
                    sep_tol: float, mu_tol: float, seed: int,
                    stat: str = "depth_aperture_pct") -> np.ndarray:
    """One control row per signal row, drawn at random among the matches.

    The same construction `probe_splitting_signals.summarise` used for the
    AUC, so the threshold is calibrated on the distribution the separation
    was measured on -- not on the raw control, whose pairs sit a median
    58.11 deg apart against the co-envelope 15.06 and are therefore far
    apart for reasons that have nothing to do with being distinct regions.
    """
    rng = np.random.default_rng(seed)
    dsep = de.sep_deg.to_numpy(dtype=float)
    dmu = 0.5 * (de.mu_a.to_numpy(dtype=float) + de.mu_b.to_numpy(dtype=float))
    col = de[stat].to_numpy(dtype=float)
    ssep = sig.sep_deg.to_numpy(dtype=float)
    smu = 0.5 * (sig.mu_a.to_numpy(dtype=float)
                 + sig.mu_b.to_numpy(dtype=float))

    # Binned, not scanned.  The pairwise scan is O(n_signal x n_control),
    # which at 143k x 160k does not finish.  Bins of exactly one tolerance
    # mean every match lies in one of 3 x 3 neighbouring bins, so the
    # candidate set is EXACT once filtered -- a speed-up, not an
    # approximation.  `_matched_slow` is kept so a test can prove it.
    bs = np.floor(dsep / sep_tol).astype(np.int64)
    bm = np.floor(dmu / mu_tol).astype(np.int64)
    buckets: dict = {}
    for k, key in enumerate(zip(bs.tolist(), bm.tolist())):
        buckets.setdefault(key, []).append(k)
    buckets = {k: np.asarray(v) for k, v in buckets.items()}

    qs = np.floor(ssep / sep_tol).astype(np.int64)
    qm = np.floor(smu / mu_tol).astype(np.int64)
    out = []
    for n in range(len(ssep)):
        cand = [buckets[(qs[n] + i, qm[n] + j)]
                for i in (-1, 0, 1) for j in (-1, 0, 1)
                if (qs[n] + i, qm[n] + j) in buckets]
        if not cand:
            continue
        w = np.concatenate(cand)
        ok = ((np.abs(dsep[w] - ssep[n]) <= sep_tol)
              & (np.abs(dmu[w] - smu[n]) <= mu_tol))
        # SORTED: the buckets are concatenated in bucket order, the scan
        # walks the control table in row order, and `rng.integers` would
        # otherwise pick a different element of the SAME candidate set.
        # Sorting makes the two bit-identical and the draw reproducible.
        w = np.sort(w[ok])
        if w.size:
            out.append(col[w[int(rng.integers(w.size))]])
    v = np.asarray(out, dtype=float)
    return v[np.isfinite(v)]


def _matched_slow(sig, de, *, sep_tol, mu_tol, seed, stat):
    """The O(n*m) scan the binned matcher replaced.  Reference only."""
    rng = np.random.default_rng(seed)
    dsep = de.sep_deg.to_numpy(dtype=float)
    dmu = 0.5 * (de.mu_a.to_numpy(dtype=float) + de.mu_b.to_numpy(dtype=float))
    col = de[stat].to_numpy(dtype=float)
    out = []
    for r in sig.itertuples(index=False):
        ok = ((np.abs(dsep - r.sep_deg) <= sep_tol)
              & (np.abs(dmu - 0.5 * (r.mu_a + r.mu_b)) <= mu_tol))
        w = np.flatnonzero(ok)
        if w.size:
            out.append(col[w[int(rng.integers(w.size))]])
    v = np.asarray(out, dtype=float)
    return v[np.isfinite(v)]


def theta_from(sig: pd.DataFrame, de: pd.DataFrame, cfg: dict,
               *, n_resample: int | None = None,
               stat: str | None = None) -> tuple[float, float, int]:
    """``(theta, sd across draws, n per draw)``.

    The draw is a nuisance parameter, so it is averaged out rather than
    fixed by a lucky seed -- and its spread is reported beside the mean, so
    a reader can see whether the averaging mattered.
    """
    q = 100.0 * float(cfg["target_false_merge_rate"])
    n = int(cfg["n_resample"] if n_resample is None else n_resample)
    th, sizes = [], []
    for s in range(n):
        v = matched_control(sig, de, sep_tol=float(cfg["match_sep_deg"]),
                            mu_tol=float(cfg["match_mu"]),
                            seed=int(cfg["seed"]) + s,
                            stat=stat or cfg["statistic"])
        if v.size < 100:
            continue
        th.append(float(np.percentile(v, q)))
        sizes.append(v.size)
    if not th:
        return float("nan"), float("nan"), 0
    return (float(np.mean(th)), float(np.std(th)),
            int(np.median(sizes)))


def main() -> int:
    cfg = load_config()
    reg = cfg.preregistered.splitting
    if reg is None:
        print("preregistered.splitting is missing: nothing to calibrate")
        return 2
    tag = reg["track_set"]
    stat = reg["statistic"]

    print("CALIBRATE THE SPLITTING THRESHOLD, on the control alone")
    print(f"  registered   docs/plans/splitting_rule.md")
    print(f"  statistic    {stat}   (rank form only; field-unit licensed="
          f"{reg['field_unit_form_licensed']})")
    print(f"  control      {reg['control']}, verdict from "
          f"{reg['control_verdict_source']}")
    print(f"  matching     |dsep| <= {reg['match_sep_deg']} deg, |dmu| <= "
          f"{reg['match_mu']}, {reg['matching']}")
    print(f"  target       {reg['target_false_merge_rate']:.0%} false merges "
          f"on pairs KNOWN to be separate")
    print(f"  track set    {tag}")
    print(f"  may_use_kmas {reg['may_use_kmas']}   "
          f"agreement_is_outcome {reg['agreement_is_outcome']}")
    print(f"  registered threshold_pct: {reg['threshold_pct']}")

    seeding = reg.get("aperture_seeding", "kmas_group_positions")
    if seeding == "persistent_maxima":
        # The RE-REGISTERED form: both classes come from one product and
        # KMAS is not read at all.  `within` are the candidate splits,
        # `cross` are known-separate by the detector's own connectivity.
        mp_ = pd.read_parquet(probe_dir() / MAXIMA)
        sig = mp_[mp_.klass == "within"].dropna(
            subset=[stat, "sep_deg", "mu_a", "mu_b"]).reset_index(drop=True)
        de = mp_[mp_.klass == "cross"].dropna(
            subset=[stat, "sep_deg", "mu_a", "mu_b"]).reset_index(drop=True)
        print(f"\n  seeding      {seeding} -- KMAS IS NOT READ")
        print(f"  within-object pairs {len(sig)}, cross-object control "
              f"{len(de)}, over {mp_.frame_index.nunique()} frames")
    else:
        sp = pd.read_parquet(probe_dir() / SPATIAL)
        ct = pd.read_parquet(probe_dir() / CONTROLS)
        sig = sp[sp.set_tag == tag].dropna(subset=[stat, "sep_deg",
                                                   "mu_a", "mu_b"])
        de = ct[(ct.set_tag == tag)
                & (ct.control == reg["control"])].reset_index(drop=True)
        print(f"\n  co-envelope pair-epochs {len(sig)}, "
              f"different-envelope control rows {len(de)}")

    print("\n" + "=" * 72)
    print("1.  theta: the depth at which 5% of KNOWN-SEPARATE pairs merge")
    print("=" * 72)
    theta, sd, n_per = theta_from(sig, de, reg)
    print(f"  matched control n per draw   {n_per}")
    print(f"  draws                        {reg['n_resample']} "
          f"(seed {reg['seed']})")
    print(f"  THETA = {theta:.4f} percentile points   "
          f"(sd across draws {sd:.4f})")
    d = sig[stat].to_numpy(dtype=float)
    yield_frac = float(np.mean(d >= theta))
    print(f"  co-envelope pair-epochs at or above theta: {yield_frac:.4f} "
          f"({int((d >= theta).sum())} of {len(d)})")
    print("  That yield is a LOWER BOUND: the control's separate pairs are "
          "separated by\n  quiet Sun, so their saddles are deeper than real "
          "sub-structure inside one\n  envelope.  The rule under-splits by "
          "construction and cannot manufacture a split.")

    print("\n" + "=" * 72)
    print("2.  is theta FLAT IN mu?  (an observer-locked threshold is H1)")
    print("=" * 72)
    edges = list(reg["mu_bins"])
    mus = 0.5 * (sig.mu_a.to_numpy(dtype=float)
                 + sig.mu_b.to_numpy(dtype=float))
    dmu_c = 0.5 * (de.mu_a.to_numpy(dtype=float)
                   + de.mu_b.to_numpy(dtype=float))
    tol = float(reg["max_mu_variation"])
    rows, mu_ok = [], True
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = sig[(mus >= lo) & (mus < hi)]
        c = de[(dmu_c >= lo) & (dmu_c < hi)]
        if len(s) < 50 or len(c) < 50:
            rows.append({"mu_lo": lo, "mu_hi": hi, "n_signal": len(s),
                         "n_control": len(c), "theta": np.nan,
                         "rel_dev": np.nan, "within_tol": None})
            print(f"  mu {lo:.2f}-{hi:.2f}  n_sig {len(s):5d}  n_ctl "
                  f"{len(c):5d}  -- too few, not evaluated")
            continue
        th_b, _, _ = theta_from(s, c.reset_index(drop=True), reg,
                                n_resample=max(10, int(reg["n_resample"]) // 4))
        dev = abs(th_b - theta) / theta
        ok = bool(dev <= tol)
        mu_ok &= ok
        rows.append({"mu_lo": lo, "mu_hi": hi, "n_signal": len(s),
                     "n_control": len(c), "theta": th_b, "rel_dev": dev,
                     "within_tol": ok})
        print(f"  mu {lo:.2f}-{hi:.2f}  n_sig {len(s):5d}  n_ctl {len(c):5d}"
              f"  theta {th_b:7.3f}  dev {dev:+.1%}  "
              f"[{'ok' if ok else 'OUTSIDE ' + format(tol, '.0%')}]")
    print(f"  mu check: {'PASS' if mu_ok else 'FAIL'} "
          f"(tolerance {tol:.0%} of the pooled theta)")

    print("\n" + "=" * 72)
    print("3.  TRANSFER: is the calibrated statistic the DEPLOYED one?")
    print("=" * 72)
    if not reg.get("transfer_required", True):
        print("  VACUOUS BY RE-REGISTRATION, not waived.  The apertures are "
              "seeded ON the\n  maxima, so the calibrated and the deployed "
              "statistic are ONE object and\n  there is nothing to transfer "
              "between.  The superseded floors and what they\n  measured "
              "are kept in config under `superseded_transfer_check`:")
        sc = reg["superseded_transfer_check"]
        print(f"    applied to {sc['applied_to']}: coincidence floor "
              f"{sc['min_peak_coincidence']} (measured 0.0934), "
              f"Spearman floor\n    {sc['min_depth_spearman']} "
              f"(measured 0.8880) -- verdict {sc['verdict']}")
        same = float(sig.same_peak.mean()) if "same_peak" in sig else float("nan")
        print(f"  both seeds on ONE maximum: {same:.4f} (should be ~0 when "
              f"the seeds ARE maxima)")
        coinc = rho = float("nan")
        tr_ok = True
        n_ctl_min = int(reg.get("control_min_n", 0))
        print(f"\n  the guard that REPLACES it: control pairs available "
              f"{len(de)} against a\n  registered floor of {n_ctl_min} "
              f"-- {'ok' if len(de) >= n_ctl_min else 'TOO FEW'}")
        tr_ok = tr_ok and len(de) >= n_ctl_min
    else:
        tc = reg["transfer_check"]
        have = {"depth_peak_pct", "apmax_is_peak_a", "apmax_is_peak_b"} <= set(sp)
        if not have:
            print("  pairs_spatial.parquet predates the deployable columns.")
            print("  Re-run `python pipelines/probe_splitting_signals.py` -- the "
                  "columns are\n  ADDITIVE (depth_peak_pct, apmax_is_peak_*) and "
                  "change no published number.")
            print("  TRANSFER CHECK: NOT RUN -> no threshold is written.")
            coinc = rho = float("nan")
            tr_ok = False
        else:
            both = sig.apmax_is_peak_a.to_numpy(dtype=bool) & \
                sig.apmax_is_peak_b.to_numpy(dtype=bool)
            coinc = float(both.mean())
            m = np.isfinite(sig[stat].to_numpy(dtype=float)) & \
                np.isfinite(sig.depth_peak_pct.to_numpy(dtype=float))
            x = sig[stat].to_numpy(dtype=float)[m]
            y = sig.depth_peak_pct.to_numpy(dtype=float)[m]
            rho = float(np.corrcoef(_rank(x), _rank(y))[0, 1]) if m.sum() > 10 \
                else float("nan")
            same = float(sig.same_peak.mean())
            print(f"  aperture maximum IS the basin's peak, both apertures: "
                  f"{coinc:.4f}  (floor {tc['min_peak_coincidence']})")
            print(f"  aperture depth against MAXIMA depth, Spearman: {rho:.4f}  "
                  f"(floor {tc['min_depth_spearman']}, n={int(m.sum())})")
            print(f"  both groups on ONE maximum (no pair to split at): "
                  f"{same:.4f}")
            tr_ok = (coinc >= float(tc["min_peak_coincidence"])
                     and rho >= float(tc["min_depth_spearman"]))
            print(f"  transfer check: {'PASS' if tr_ok else 'FAIL'}")

            # ---- 3b.  REPORTED, NOT THE REGISTERED CHECK, DECIDES NOTHING ----
            # The question the registered check was a proxy for: applied at
            # theta, do the two forms make the SAME call?  That is the
            # operational quantity, and it is printed here so the failure above
            # can be diagnosed rather than merely obeyed.  It does not enter
            # `tr_ok` and it must not be substituted for the registered check --
            # that would be choosing the statistic after seeing the answer.
            da = x >= theta
            dp = y >= theta
            ratio = (sig.apmax_a.to_numpy(dtype=float)
                     / sig.peak_a_value.to_numpy(dtype=float))
            print(f"\n  reported, decides nothing:")
            print(f"    same split/no-split call at theta: "
                  f"{float(np.mean(da == dp)):.4f} "
                  f"(aperture splits {float(da.mean()):.4f}, peak form "
                  f"{float(dp.mean()):.4f})")
            print(f"    aperture max / basin peak value, median "
                  f"{float(np.nanmedian(ratio)):.4f}  -- the basin's peak is "
                  f"usually OUTSIDE\n    the 1 deg aperture, which is why exact "
                  f"coincidence is rare: {float(sig.apmax_is_peak_a.mean()):.4f} "
                  f"and {float(sig.apmax_is_peak_b.mean()):.4f} singly, "
                  f"{coinc:.4f} jointly.")
            print(f"    median persistent maxima per frame: "
                  f"{float(sig.n_max_total.median()):.0f}")

    print("\n" + "=" * 72)
    print("4.  verdict")
    print("=" * 72)
    ok = bool(mu_ok and tr_ok and np.isfinite(theta))
    tab = pd.DataFrame(rows)
    tab["theta_pooled"] = theta
    tab["theta_sd"] = sd
    tab["yield_co_envelope"] = yield_frac
    tab["peak_coincidence"] = coinc
    tab["depth_spearman"] = rho
    tab["mu_check"] = mu_ok
    tab["transfer_check"] = tr_ok
    tab["may_write_threshold"] = ok
    tab.to_parquet(probe_dir() / OUT, index=False)
    man = {"theta_pct": theta if ok else None, "theta_sd": sd,
           "mu_check": mu_ok, "transfer_check": tr_ok,
           "may_write_threshold": ok,
           "yield_co_envelope": yield_frac,
           "peak_coincidence": coinc, "depth_spearman": rho,
           "registered": {k: reg[k] for k in
                          ("statistic", "control", "control_verdict_source",
                           "match_sep_deg", "match_mu", "matching",
                           "track_set", "n_resample", "seed",
                           "target_false_merge_rate")}}
    (probe_dir() / MANIFEST).write_text(json.dumps(man, indent=1))

    if ok:
        print(f"  THETA = {theta:.4f} percentile points MAY be written to")
        print(f"  preregistered.splitting.threshold_pct.")
    else:
        print("  NO THRESHOLD IS WRITTEN.  "
              f"mu check {'pass' if mu_ok else 'FAIL'}, "
              f"transfer check {'pass' if tr_ok else 'FAIL'}.")
        print("  A calibrated number whose deployed form is a different "
              "statistic, or whose\n  value depends on where the observer "
              "was, is worse than no number.")
        if np.isfinite(coinc) and coinc < float(tc["min_peak_coincidence"]) \
                and np.isfinite(rho) and rho >= float(tc["min_depth_spearman"]):
            print("\n  DIAGNOSIS, for the PI and not for the code: the two "
                  "halves of the\n  registered check DISAGREE.  "
                  "`min_depth_spearman` passes and "
                  "`min_peak_coincidence`\n  fails, and section 3b suggests "
                  "the floor was MIS-SPECIFIED rather than the\n  transfer "
                  "having failed -- it asks the aperture maximum to BE the "
                  "basin's\n  global peak, which a 1 deg aperture on a "
                  "basin that large can rarely be.\n"
                  "  THE FLOOR IS NOT EDITED HERE.  Re-specifying a "
                  "registered check after\n  seeing it fail is a "
                  "re-registration and the PI's, and lowering a floor "
                  "because\n  real data missed it is the move "
                  "`verify_pngs.py` was explicitly built not to make.")
    print("\n  Writing it ADOPTS NOTHING.  Applying the rule, re-running the "
          "W3b gate and\n  re-measuring KMAS recall is the next step, and "
          "adoption is the PI's.")
    print(f"\n-> {probe_dir() / OUT}")
    print(f"-> {probe_dir() / MANIFEST}")
    return 0


def _rank(x: np.ndarray) -> np.ndarray:
    from stereo_butterflai.detect.surrogates import rankdata
    return rankdata(x)


if __name__ == "__main__":
    raise SystemExit(main())
