#!/usr/bin/env python
"""Arm B's negative tail, against nulls that keep the autocorrelation.

    python pipelines/probe_splitting_nulls.py
    python pipelines/probe_splitting_nulls.py --surrogates 999

THE QUESTION.  At 6 hours, 10.8% of blended pair-runs sit beyond z = -2
against the published epoch-shuffle null, where 12 hours put 2.6% there.
Read alone that is asynchrony appearing when the cadence can resolve it --
the thing Arm B was built to find.  But the POSITIVE tail grew too (9.9% ->
16.1%), and a null that destroys all temporal ordering inflates |z| on both
sides when the sampling gets finer, because finer samples are smoother.  So
the epoch shuffle cannot say whether any of that tail is real.  This asks a
null that can.

WHAT IS MEASURED FIRST, BECAUSE IT WAS ASSERTED.  That 6-hourly series are
more autocorrelated than 12-hourly ones is the MECHANISM behind the claim
above, and it was stated in the note before it was measured.  Section 1 of
the output measures it.  If it is false, the explanation is wrong and the
report says so.

THREE NULLS, NOT ONE.  Each keeps a series' own temporal structure and
destroys only the relationship between the two, under a different
assumption: a circular shift (autocorrelation preserved exactly, p floored
at 1/n), a block permutation (preserved out to a MEASURED block length), and
a phase randomisation (the whole autocorrelation function preserved, the
amplitude distribution Gaussianised).  The published epoch shuffle is run
beside them as the baseline.  One choice of null is a choice; three that
agree are an answer.

EMPIRICAL p, NOT A z.  A rank correlation from nine epochs is not Gaussian,
and defect D30 is this project's record of what assuming otherwise costs --
a Poisson floor on a mean that returned 0.015 sigma for a 7% modulation,
quietly, in the reassuring direction.  Under a CORRECT null the empirical
p-values are uniform, so the fraction below a threshold is the diagnostic and
needs no distributional assumption at all.

NOT A PRE-REGISTRATION, AND IT SELECTS NOTHING.  A diagnostic, outside the
hashed stage chain, keyed on nothing.  No splitting rule is implemented or
implied, and no run is kept or dropped on the strength of a p-value.
"""

from __future__ import annotations

import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai import provenance, resources                     # noqa: E402
from stereo_butterflai.detect import apertures, surrogates as SU        # noqa: E402

from _w6b_common import probe_dir                                       # noqa: E402

#: Grid step per sampling, in days.  The series are put on a REGULAR grid
#: before any null runs: a gap compressed away turns a 24-hour step into a
#: 12-hour one and hands the null structure the data do not have.
GRID_DAYS = {"fits12_contrast": 0.5, "fits12_pct": 0.5,
             "png12": 0.5, "png6": 0.25}

#: A run needs this many epochs with BOTH apertures finite.  The same floor
#: the Arm B report uses, so the populations are the same ones.
MIN_EPOCHS = 6

#: A series gappier than this on its own grid is refused rather than filled:
#: the phase-randomised null has to interpolate holes, and interpolating a
#: third of a series invents the very smoothness under test.
MAX_GAP_FRAC = 0.25

#: Reported at several thresholds, never one.  Under a correct null the
#: empirical p is uniform, so each column should read its own threshold.
P_LEVELS = (0.05, 0.10, 0.20)


def self_test(rng, n_pairs: int = 300, n_sur: int = 199) -> pd.DataFrame:
    """The argument, on synthetic series whose answer is known.

    Two AR(1) series drawn independently have NO relationship, so a correct
    null returns p < 0.05 for 5% of pairs.  Running every null over the
    lag-1 values the real series actually show says which null can be
    believed at which cadence -- measured here rather than argued, and
    reproducible, because an argument about a null that lives only in prose
    is an argument nobody can check.
    """
    def ar1(n, rho):
        e = rng.normal(size=n)
        y = np.empty(n)
        y[0] = e[0]
        for i in range(1, n):
            y[i] = rho * y[i - 1] + np.sqrt(1 - rho * rho) * e[i]
        return y

    rows = []
    for rho in (0.00, 0.21, 0.28, 0.49, 0.59, 0.85):
        for n in (9, 20, 40):
            hit = {k: 0 for k in SU.SURROGATES}
            for _ in range(n_pairs):
                a, b = ar1(n, rho), ar1(n, rho)
                rb = SU.rankdata(b)
                obs = float(SU.rank_corr_many(SU.rankdata(a), rb)[0])
                for name, fn in SU.SURROGATES.items():
                    s = (fn(a, n_sur, rng, 2) if name == "block"
                         else fn(a, n_sur, rng))
                    null = SU.rank_corr_many(SU.rankdata(s), rb)
                    if SU.tail_pvalue(obs, null, "two") < 0.05:
                        hit[name] += 1
            for name, h in hit.items():
                rows.append({"lag1": rho, "n": n, "null": name,
                             "reject_rate": h / n_pairs})
    return pd.DataFrame(rows)


def _grid(g: pd.DataFrame, dt: float):
    """A run's two series on a regular time grid, NaN where unobserved."""
    t = g.t_days.to_numpy(float)
    k = np.rint((t - t.min()) / dt).astype(int)
    n = int(k.max()) + 1
    out = {}
    for c in ("y_a", "y_b", "mu_a", "mu_b"):
        v = np.full(n, np.nan)
        v[k] = g[c].to_numpy(float)
        out[c] = v
    return out, n


def _one(args):
    """One run, one sampling: the observed rho and its p under each null."""
    run_key, sampling, rec, n_sur, seed = args
    dt = GRID_DAYS[sampling]
    g = pd.DataFrame(rec)
    grid_, n = _grid(g, dt)
    ya, yb, mua, mub = (grid_["y_a"], grid_["y_b"],
                        grid_["mu_a"], grid_["mu_b"])
    ok = np.isfinite(ya) & np.isfinite(yb)
    n_present = int(ok.sum())
    gap = 1.0 - n_present / n if n else 1.0
    row = {"run_key": run_key, "sampling": sampling, "n_grid": n,
           "n_present": n_present, "gap_frac": gap,
           "lag1_a": np.nan, "lag1_b": np.nan, "block": np.nan,
           "obs_rho": np.nan, "p_floor": np.nan, "usable": False}
    if n_present < MIN_EPOCHS or gap > MAX_GAP_FRAC:
        return row

    # mu-regressed, exactly as the published Arm B does it
    ra = apertures.regress_out(ya, mua)
    rb = apertures.regress_out(yb, mub)
    ok = np.isfinite(ra) & np.isfinite(rb)
    if ok.sum() < MIN_EPOCHS:
        return row
    row["lag1_a"] = SU.lag1_autocorr(ra)
    row["lag1_b"] = SU.lag1_autocorr(rb)
    block = SU.decorrelation_length(ra)
    row["block"] = block

    rb_rank = SU.rankdata(rb[ok])
    row["obs_rho"] = float(SU.rank_corr_many(SU.rankdata(ra[ok]),
                                             rb_rank)[0])
    row["p_floor"] = 1.0 / (1 + n_sur)
    rng = np.random.default_rng(seed)
    for name, fn in SU.SURROGATES.items():
        # The surrogate is built on the GRID (gaps included) and scored on
        # the epochs that survive, so a shift moves a value across a real
        # hole rather than across a hole the compression invented.
        s = (fn(ra, n_sur, rng, block) if name == "block"
             else fn(ra, n_sur, rng))
        s = s[:, ok]
        good = np.isfinite(s).all(axis=1)
        if not good.any():
            row[f"p_left_{name}"] = row[f"p_right_{name}"] = np.nan
            continue
        null = SU.rank_corr_many(SU.rankdata(s[good]), rb_rank)
        row[f"p_left_{name}"] = SU.tail_pvalue(row["obs_rho"], null, "left")
        row[f"p_right_{name}"] = SU.tail_pvalue(row["obs_rho"], null, "right")
        if name == "circular":
            # Only n - 1 distinct shifts exist, so this null's p cannot go
            # below 1/n however extreme the data are.  Recorded per run.
            row["p_floor_circular"] = 1.0 / max(2, n)
    row["usable"] = True
    return row


def main() -> int:
    ap_ = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap_.add_argument("--surrogates", type=int, default=499)
    ap_.add_argument("--workers", type=int, default=0)
    ap_.add_argument("--seed", type=int, default=20261216)
    ap_.add_argument("--no-self-test", action="store_true",
                     help="skip the synthetic calibration (section 0)")
    a = ap_.parse_args()
    t0 = time.time()
    resources.apply_thread_limits(1)

    src = probe_dir() / "cadence_series.parquet"
    if not src.exists():
        print(f"missing {src} -- run probe_splitting_cadence.py first")
        return 1
    ser = pd.read_parquet(src)
    cad = pd.read_parquet(probe_dir() / "pairs_cadence.parquet")

    cols = ["t_days", "y_a", "y_b", "mu_a", "mu_b"]
    jobs = []
    for (sampling, run_key), g in ser.groupby(["sampling", "run_key"],
                                              sort=True):
        jobs.append((run_key, sampling,
                     g.sort_values("t_days")[cols].to_dict("list"),
                     a.surrogates,
                     abs(hash((run_key, sampling, a.seed))) % (2 ** 31)))

    print("Arm B's tail against nulls that keep the autocorrelation")
    print(f"  {len(jobs)} (run, sampling) series, {a.surrogates} surrogates "
          f"each, {len(SU.SURROGATES)} nulls")
    nw = resources.worker_count(a.workers or None)
    print(f"  {nw} workers", flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=nw) as ex:
        for i, r in enumerate(ex.map(_one, jobs, chunksize=16), start=1):
            rows.append(r)
            if i % 1000 == 0:
                print(f"    {i}/{len(jobs)}  {time.time() - t0:7.1f}s",
                      flush=True)
    d = pd.DataFrame(rows)
    d.to_parquet(probe_dir() / "cadence_nulls.parquet", index=False)
    u = d[d.usable].copy()

    order = ["fits12_contrast", "fits12_pct", "png12", "png6"]

    if not a.no_self_test:
        print("\n0. DO THE NULLS WORK?  Rejection rate at a nominal 0.05 on "
              "UNRELATED\n   AR(1) pairs -- series built to have no "
              "relationship at all.  A null\n   that reads above 0.05 here "
              "invents signal on autocorrelated data.")
        st = self_test(np.random.default_rng(a.seed))
        st.to_parquet(probe_dir() / "null_self_test.parquet", index=False)
        for n in sorted(st.n.unique()):
            print(f"   n = {n} epochs")
            print("     " + f"{'lag-1':>7}"
                  + "".join(f"{k:>10}" for k in SU.SURROGATES))
            for rho in sorted(st.lag1.unique()):
                line = f"     {rho:>7.2f}"
                for k in SU.SURROGATES:
                    v = st[(st.n == n) & (st.lag1 == rho)
                           & (st.null == k)].reject_rate.iloc[0]
                    line += f"{v:>10.3f}"
                print(line)

    print("\n1. THE MECHANISM, MEASURED.  Is a 6-hourly series really more "
          "autocorrelated\n   than a 12-hourly one?  Lag-1 of the "
          "mu-regressed aperture series.")
    print(f"   {'sampling':<16} {'runs':>5} {'lag-1 a':>9} {'lag-1 b':>9}"
          f" {'block L':>9} {'gap':>7}")
    for k in order:
        g = u[u.sampling == k]
        print(f"   {k:<16} {len(g):>5} {g.lag1_a.median():>9.4f} "
              f"{g.lag1_b.median():>9.4f} {g.block.median():>9.1f} "
              f"{g.gap_frac.median():>7.4f}")

    print("\n2. THE NULLS DO WHAT THEY CLAIM.  Fraction of runs with an "
          "empirical\n   p below each level.  Under a CORRECT null each "
          "column reads its own level.")
    recs = []
    for k in order:
        g = u[u.sampling == k]
        for name in SU.SURROGATES:
            for side in ("left", "right"):
                p = g[f"p_{side}_{name}"].to_numpy(float)
                p = p[np.isfinite(p)]
                rec = {"sampling": k, "null": name, "side": side,
                       "n": int(p.size), "mean_p": float(np.mean(p))
                       if p.size else np.nan}
                for lv in P_LEVELS:
                    rec[f"frac_p_lt_{lv:g}"] = (float(np.mean(p < lv))
                                                if p.size else np.nan)
                recs.append(rec)
    tab = pd.DataFrame(recs)
    tab.to_parquet(probe_dir() / "cadence_null_rates.parquet", index=False)
    for side in ("left", "right"):
        lab = ("LEFT  (apertures ANTI-correlated: the asynchrony tail)"
               if side == "left" else
               "RIGHT (apertures correlated: one region)")
        print(f"\n   {lab}")
        hdr = "  ".join(f"p<{lv:g}".rjust(7) for lv in P_LEVELS)
        print(f"   {'sampling':<16} {'null':<9} {hdr}  {'mean p':>7}")
        for k in order:
            for name in SU.SURROGATES:
                r = tab[(tab.sampling == k) & (tab.null == name)
                        & (tab.side == side)].iloc[0]
                vals = "  ".join(f"{r[f'frac_p_lt_{lv:g}']:7.4f}"
                                 for lv in P_LEVELS)
                print(f"   {k:<16} {name:<9} {vals}  {r.mean_p:>7.4f}")

    print("\n3. THE CIRCULAR NULL CANNOT BE COMPARED ACROSS CADENCES, and "
          "that is\n   a property of the null, not a result.")
    for k in order:
        g = u[u.sampling == k]
        if "p_floor_circular" in g:
            print(f"   {k:<16} median 1/n = "
                  f"{g.p_floor_circular.median():.4f}  "
                  f"(p < 0.05 is unreachable for "
                  f"{float(np.mean(g.p_floor_circular > 0.05)):.1%} of runs)")
    print("   Its resolution is 1/n and n is EXACTLY what the cadence "
          "changes, so a\n   6 h / 12 h ratio from this null measures its "
          "own floor lifting.  It is\n   the strictest null and the wrong "
          "instrument for this comparison.")

    print("\n4. THE ANSWER.  Does the 6-hour negative tail survive a null "
          "that keeps\n   the autocorrelation?  png6 against png12, the "
          "same nulls, left side,\n   at p < 0.1 (nominal 0.1000 under a "
          "correct null).")
    print(f"   {'null':<9} {'png12':>9} {'png6':>9} {'ratio':>8}  what it "
          "means")
    verdict = {}
    for name in SU.SURROGATES:
        a12 = tab[(tab.sampling == "png12") & (tab.null == name)
                  & (tab.side == "left")].iloc[0]["frac_p_lt_0.1"]
        a6 = tab[(tab.sampling == "png6") & (tab.null == name)
                 & (tab.side == "left")].iloc[0]["frac_p_lt_0.1"]
        verdict[name] = {"png12": float(a12), "png6": float(a6)}
        ratio = a6 / a12 if a12 else np.nan
        note = {"epoch": "the published null -- destroys autocorrelation",
                "circular": "floor-limited; see 3, NOT a cadence comparison",
                "block": "preserves lag 1 only; L = 2 at both cadences",
                "ft": "spectrum preserved, no length-dependent floor"}[name]
        print(f"   {name:<9} {a12:>9.4f} {a6:>9.4f} {ratio:>8.2f}  {note}")

    print("\n5. THE EXCESS OVER THE NULL'S OWN EXPECTATION, which is the "
          "number that\n   matters: a rate equal to its threshold is NO "
          "signal, not a weak one.")
    print(f"   {'sampling':<16} {'side':<6} {'p<0.05':>8} {'runs':>6} "
          f"{'expected':>9} {'excess':>8} {'pts':>7}")
    exrows = []
    for k in ("png12", "png6"):
        g = u[u.sampling == k]
        for side in ("left", "right"):
            pv = g[f"p_{side}_ft"].to_numpy(float)
            pv = pv[np.isfinite(pv)]
            n = pv.size
            hit = int(np.sum(pv < 0.05))
            exp = 0.05 * n
            exrows.append({"sampling": k, "side": side, "n": n,
                           "hits": hit, "expected": exp,
                           "excess_points": 100.0 * (hit - exp) / n
                           if n else np.nan})
            print(f"   {k:<16} {side:<6} {hit / n:>8.4f} {hit:>6d} "
                  f"{exp:>9.1f} {hit - exp:>+8.1f} "
                  f"{100.0 * (hit - exp) / n:>+7.2f}")
    pd.DataFrame(exrows).to_parquet(
        probe_dir() / "cadence_null_excess.parquet", index=False)

    print("\n6. ARE THE SURVIVORS A CLASS?  png6, phase-randomised null, "
          "p < 0.05.\n   An excess that is real should look like something; "
          "a chance excess\n   looks like the population it was drawn "
          "from.")
    g = u[u.sampling == "png6"].merge(
        cad[cad.sampling == "png6"][["run_key", "sep_deg", "duration_days",
                                     "mu_median_a", "n_epochs_present"]],
        on="run_key", how="left")
    groups = {"left tail": g[g.p_left_ft < 0.05],
              "the rest": g[(g.p_left_ft >= 0.05) & (g.p_right_ft >= 0.05)],
              "right tail": g[g.p_right_ft < 0.05]}
    print(f"   {'':<20}" + "".join(f"{k:>18}" for k in groups))
    for c in ("sep_deg", "duration_days", "mu_median_a", "lag1_a",
              "obs_rho"):
        line = f"   {c:<20}"
        for v in groups.values():
            s = v[c].to_numpy(float)
            s = s[np.isfinite(s)]
            line += f"{np.median(s):>18.3f}" if s.size else f"{'--':>18}"
        print(line)
    print(f"   {'n runs':<20}"
          + "".join(f"{len(v):>18d}" for v in groups.values()))

    provenance.write_manifest(
        probe_dir() / "probe_splitting_nulls.manifest.json",
        provenance.build_manifest(
            step="probe_splitting_nulls",
            inputs=[str(src)],
            outputs=[str(probe_dir() / "cadence_nulls.parquet")],
            params={"n_surrogates": a.surrogates, "min_epochs": MIN_EPOCHS,
                    "max_gap_frac": MAX_GAP_FRAC, "verdict": verdict,
                    "selects_nothing": True, "registers_nothing": True}))
    print(f"\n{len(u)} usable series of {len(d)}   "
          f"-> {probe_dir() / 'cadence_nulls.parquet'}")
    print(f"done in {time.time() - t0:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
