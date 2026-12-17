#!/usr/bin/env python
"""Diagnostic: can the baseline detector's mu-dependent death rate be FIXED?

**Outside the hashed stage chain**, the same standing as
``probe_kmas_agreement.py`` and ``probe_splitting_signals.py``: it reads
products W5 and W10 already wrote, writes parquet into
``data/probe_mu_death/``, is keyed on nothing and read by nothing.
``config/project.yaml`` is untouched, so no W4, W5, W6 or W10 product goes
stale, and **no published number moves**.

THE QUESTION, put by the PI on 2026-12-16, is the open item W10 recorded
and did not attempt: the terminator gate failed on the baseline set, the
mechanism was measured -- the death rate depends on the WINNING OBSERVER'S
mu, 1.281 (strict) and 1.391 (dominant_parent) between mu < 0.5 and
mu >= 0.9 -- and nobody had tried to repair it.  A region lost because its
best observer saw it obliquely is a detector failure counted as a region
that did not come back, so the repair is worth something real: the baseline
catalogue recovers **0.9434** of near-side KMAS groups against the promoted
set's **0.5390**, and Headline A is bought in recall.

**IT SELECTS NOTHING, AND IT MAY NOT.**  Every repair below is scored
against the gate statistic, and a repair CHOSEN because it passes that gate
is an operating point re-picked after the gate failed -- the pattern that
halted the splitting rule three times, and D4's shape one layer down.  So:
no cell is named, no threshold is written, `max_sigma` is not touched, the
headline set is not moved, and `preregistered.survival.gate_verdict` is left
exactly as the PI recorded it.  Sections 1 and 2 report a LADDER and a
SURFACE, never a pick.

WHAT IS ASKED, IN ORDER
-----------------------
**Section 0 -- where the deaths actually are.**  A track end is not one
thing.  It is decomposed, with no threshold anywhere, into:

* ``policy_end``   -- the node HAS a successor edge; the identity policy
  ended the track anyway (a merge, or a split the policy does not carry).
  Bookkeeping, not disappearance.
* ``unassociated`` -- no successor edge, but a detection sits within
  ``RADIUS_DEG`` of the rotation-predicted position one frame later.  The
  tracker lost it.
* ``undetected``   -- no successor edge and nothing there at all.  The
  detector lost it.

The split matters because the three have different repairs, and only one of
them is downstream of the detector.

**Section 1 -- repair A, the gap horizon.**  Free: the five gap rungs
(0, 1, 2, 4, 6) are track sets W5 already built.  If the death is a flicker
-- the object dips below threshold for a frame and comes back -- a wider
horizon bridges it, and a MU-DEPENDENT flicker is repaired preferentially.

**Section 2 -- repair B, a per-mu peak-contrast floor.**  The mechanism
points here: at equal area the limb objects are DIMMER, so they sit nearer
the threshold.  The floor is a QUANTILE of each mu bin's own contrast
distribution -- rank-based, per-bin, no functional form, `drift_mu.py`'s
pattern (D28 not repeated), and deliberately **not fitted to the death
rate**, which would make the gate pass by construction.  Reported as a
ladder in q.

**Section 3 -- is it the OBJECT DEFINITION?**  The mu ratio and the m = 3
share are measured on every licensed cell, against each cell's own measured
blending (the fraction of nodes in a merge or a split).  If the mu
dependence tracks blending, the death rate is a symptom of a mu-dependent
object definition -- the same foreshortening that failed the splitting
rule's mu check at attempt 2 -- and no downstream repair can reach it.

**Section 4 -- IS THE GATE A COUNTING STATISTIC?**  W4's caveat (1) says
``sigma = frac_m * sqrt(N / n_bins)`` exactly, and that roughly half the
promotion margin was counting rather than physics: *quote the decomposition,
never sigma alone*.  The W10 pre-registration did not carry that caveat
over, and the two sets it compares differ by 2.4x in detections and 6x in
deaths.  So the baseline is SUBSAMPLED to the promoted set's death count,
with the rule held fixed, and the amplitude and the significance are read
apart.  This is a control on my own registration, not a repair.

Nothing here is a gate, nothing here decides, and every row carries
``decides = False``.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(ROOT.parent) not in sys.path:
    sys.path.insert(0, str(ROOT.parent))

from stereo_butterflai import grid                      # noqa: E402
from stereo_butterflai.config import load_config        # noqa: E402
from stereo_butterflai.provenance import (              # noqa: E402
    build_manifest, write_manifest)
from stereo_butterflai.track import rotation            # noqa: E402

from _w5_common import nodes_path                       # noqa: E402
from _w10_common import (l0_and_time, ladder_sets,      # noqa: E402
                         set_tag, tracker)
from test_terminator_gate import _profile               # noqa: E402

#: How near a detection must sit to the rotation-predicted position for the
#: death to count as the TRACKER's loss rather than the DETECTOR's.  Generous
#: on purpose -- the question is "is anything there", not "is it the same
#: object", and a tight radius would charge the detector for the tracker's
#: misses.  At 8 deg it is wider than the median identity-edge separation and
#: wider than one frame of differential drift at any latitude.
RADIUS_DEG = 8.0

#: The mu bins repair B quantiles within.  W6's ``drift_mu`` bin ladder,
#: verbatim -- a table, never a functional form (D28), nothing forced
#: monotone (D20).
MU_EDGES = np.arange(0.0, 1.0001, 0.1)

#: The ladder repair B is reported over.  0.0 is "no floor" and is the
#: published catalogue, so the ladder always contains its own control.
Q_LADDER = (0.0, 0.2, 0.4, 0.6, 0.8)

#: Section 4's subsample fractions.  Spans the promoted set's death count
#: (about 0.17 of the baseline's under `strict`) from both sides.
FRAC_LADDER = (1.0, 0.75, 0.50, 0.35, 0.25, 0.15, 0.10)

ROT_DAYS = 27.2753


def probe_dir() -> Path:
    d = load_config().path("data_root") / "probe_mu_death"
    d.mkdir(parents=True, exist_ok=True)
    return d


def _shuffle_sigma(cmd, is_end, pos, t_days, rng, n_shuffle):
    """m = 3 share of the death rate, and its within-rotation shuffle z.

    The shuffle permutes WHICH nodes are ends inside each Carrington
    rotation, so the per-rotation death count and the longitude distribution
    of detections both survive and only the link between them is destroyed.
    Never a Poisson floor: the bin value is a RATE, not a count (D30).
    """
    *_, m3 = _profile(cmd, is_end)
    rot = (t_days[pos] / ROT_DAYS).astype(np.int64)
    order = np.argsort(rot, kind="stable")
    groups = np.split(order, np.flatnonzero(np.diff(rot[order])) + 1)
    null = np.empty(int(n_shuffle))
    for s in range(int(n_shuffle)):
        sh = is_end.copy()
        for gi in groups:
            sh[gi] = rng.permutation(is_end[gi])
        null[s] = _profile(cmd, sh)[5]
    z = (m3 - np.nanmean(null)) / max(float(np.nanstd(null)), 1e-12)
    return float(m3), float(z)


def _mu_ratio(mu, flag):
    lo, hi = mu < 0.5, mu >= 0.9
    if not lo.any() or not hi.any():
        return np.nan
    a, b = float(flag[lo].mean()), float(flag[hi].mean())
    return a / b if b > 0 else np.nan


def _ends(nd, pol, last_pos):
    """A track END is its last node.  Tracks truncated by the end of the
    series did not die; they ran out of data."""
    pos = nd["pos"].to_numpy(np.int64)
    tid = nd[f"track_id_{pol}"].to_numpy()
    lastp = pd.Series(pos).groupby(tid).transform("max").to_numpy()
    return (pos == lastp) & (pos < last_pos)


# --------------------------------------------------------------- section 0
def section0(nodes, l0, t_days, last_pos, pols, sets, out):
    print("\n" + "=" * 72)
    print("SECTION 0 -- a track end is not one thing")
    print("=" * 72)
    print("  policy_end    has a successor; the POLICY ended the track")
    print("  unassociated  no successor, but something is there  (tracker)")
    print("  undetected    no successor and nothing there        (detector)")
    rows = []
    for key in ("baseline_1.9x15", "adaptive_3.0x15"):
        ts = sets[key]
        nd = nodes.loc[nodes["set_tag"] == set_tag(ts)]
        if not len(nd):
            continue
        pos = nd["pos"].to_numpy(np.int64)
        lon = nd["lon"].to_numpy(float)
        lat = nd["lat"].to_numpy(float)
        mu = nd["mu_centroid"].to_numpy(float)
        area = nd["area_deg2"].to_numpy(float)
        peak = nd["peak_contrast"].to_numpy(float)
        outd = nd["out_degree"].to_numpy(np.int64)
        cmd = grid.lon_delta(lon, l0[pos])
        by_pos = {int(p): (g["lon"].to_numpy(float), g["lat"].to_numpy(float))
                  for p, g in nd.groupby("pos")}
        print(f"\n  --- {key}   n_detections {len(nd):,} ---")
        print(f"      median area    mu<0.5 {np.median(area[mu < 0.5]):7.1f}"
              f"   mu>=0.9 {np.median(area[mu >= 0.9]):7.1f} deg2")
        print(f"      median peak    mu<0.5 {np.median(peak[mu < 0.5]):7.2f}"
              f"   mu>=0.9 {np.median(peak[mu >= 0.9]):7.2f}"
              "   <-- THE MECHANISM")
        for pol in pols:
            is_end = _ends(nd, pol, last_pos)
            idx = np.flatnonzero(is_end)
            vanished = outd[idx] == 0
            found = np.zeros(len(idx), bool)
            for j, i in enumerate(idx):
                if not vanished[j]:
                    continue
                p1 = int(pos[i]) + 1
                if p1 not in by_pos:
                    continue
                dt = float(t_days[p1] - t_days[pos[i]])
                plon = rotation.predict_lon(lon[i], lat[i], dt, "howard")
                L, B = by_pos[p1]
                d = np.hypot(grid.lon_delta(L, plon)
                             * np.cos(np.radians(B)), B - lat[i])
                found[j] = bool((d <= RADIUS_DEG).any())
            klass = np.where(~vanished, "policy_end",
                             np.where(found, "unassociated", "undetected"))
            print(f"      {pol}:  {len(idx):,} deaths, "
                  f"rate {is_end.mean():.4f}, "
                  f"mu-ratio {_mu_ratio(mu, is_end):.3f}")
            for k in ("policy_end", "unassociated", "undetected"):
                f = np.zeros(len(pos), bool)
                f[idx[klass == k]] = True
                print(f"        {k:<14s} share {f[idx].mean() if len(idx) else 0:.3f}"
                      f"   n {int(f.sum()):>6,}"
                      f"   mu-ratio {_mu_ratio(mu, f):.3f}")
                rows.append(dict(set_tag=set_tag(ts), policy=pol, klass=k,
                                 n=int(f.sum()),
                                 share=float(f[idx].mean()) if len(idx) else 0.0,
                                 mu_ratio=float(_mu_ratio(mu, f)),
                                 decides=False))
            lineage = np.zeros(len(pos), bool)
            lineage[idx[vanished]] = True
            print(f"        {'LINEAGE-dead':<14s} (unassoc + undet)      "
                  f"   n {int(lineage.sum()):>6,}"
                  f"   mu-ratio {_mu_ratio(mu, lineage):.3f}")
            rows.append(dict(set_tag=set_tag(ts), policy=pol,
                             klass="lineage_dead", n=int(lineage.sum()),
                             share=float(vanished.mean()),
                             mu_ratio=float(_mu_ratio(mu, lineage)),
                             decides=False))
    df = pd.DataFrame(rows)
    df.to_parquet(out / "death_decomposition.parquet", index=False)
    return df


# --------------------------------------------------------------- section 1
def section1(nodes, l0, t_days, last_pos, pols, rng, n_shuffle, out):
    print("\n" + "=" * 72)
    print("SECTION 1 -- REPAIR A: the gap horizon.  Is the death a flicker?")
    print("=" * 72)
    gl = [s for s in ladder_sets()
          if s["detector"] == "baseline" and s["rung"] == 1.9
          and s["min_area_deg2"] == 15.0 and s["rotation_law"] == "howard"]
    gl.sort(key=lambda s: s["max_gap_frames"])
    rows = []
    for pol in pols:
        print(f"\n  --- {pol} ---")
        print(f"  {'gap':>4}{'N':>9}{'rate':>9}{'mu-ratio':>10}"
              f"{'m3 amp':>9}{'sigma':>8}")
        for ts in gl:
            nd = nodes.loc[nodes["set_tag"] == set_tag(ts)]
            if not len(nd):
                continue
            pos = nd["pos"].to_numpy(np.int64)
            mu = nd["mu_centroid"].to_numpy(float)
            cmd = grid.lon_delta(nd["lon"].to_numpy(float), l0[pos])
            is_end = _ends(nd, pol, last_pos)
            m3, z = _shuffle_sigma(cmd, is_end, pos, t_days, rng, n_shuffle)
            r = _mu_ratio(mu, is_end)
            print(f"  {int(ts['max_gap_frames']):>4}{len(nd):>9,}"
                  f"{is_end.mean():>9.4f}{r:>10.3f}{m3:>9.4f}{z:>8.2f}")
            rows.append(dict(repair="gap_horizon", policy=pol,
                             knob=float(ts["max_gap_frames"]), n=len(nd),
                             rate=float(is_end.mean()), mu_ratio=float(r),
                             m3=m3, sigma=z, decides=False))
    df = pd.DataFrame(rows)
    df.to_parquet(out / "repair_gap_horizon.parquet", index=False)
    return df


# --------------------------------------------------------------- section 2
def section2(nodes, l0, t_days, last_pos, pols, sets, rng, n_shuffle, out):
    print("\n" + "=" * 72)
    print("SECTION 2 -- REPAIR B: a per-mu PEAK-CONTRAST floor")
    print("=" * 72)
    print("  A quantile of each mu bin's OWN contrast distribution: rank-based,")
    print("  no functional form, and NOT fitted to the death rate -- fitting it")
    print("  there would make the gate pass by construction.  q = 0 is the")
    print("  published catalogue, so the ladder carries its own control.")
    nd = nodes.loc[nodes["set_tag"] == set_tag(sets["baseline_1.9x15"])]
    pos = nd["pos"].to_numpy(np.int64)
    mu = nd["mu_centroid"].to_numpy(float)
    peak = nd["peak_contrast"].to_numpy(float)
    cmd = grid.lon_delta(nd["lon"].to_numpy(float), l0[pos])
    mbin = np.clip(np.digitize(mu, MU_EDGES[1:-1]), 0, len(MU_EDGES) - 2)
    rows = []
    for pol in pols:
        is_end = _ends(nd, pol, last_pos)
        print(f"\n  --- {pol} ---")
        print(f"  {'q':>6}{'N':>9}{'rate':>9}{'mu-ratio':>10}"
              f"{'m3 amp':>9}{'sigma':>8}")
        for q in Q_LADDER:
            keep = np.ones(len(peak), bool)
            if q > 0:
                for b in range(len(MU_EDGES) - 1):
                    m = mbin == b
                    if m.sum() > 20:
                        keep[m] = peak[m] >= np.quantile(peak[m], q)
            m3, z = _shuffle_sigma(cmd[keep], is_end[keep], pos[keep],
                                   t_days, rng, n_shuffle)
            r = _mu_ratio(mu[keep], is_end[keep])
            print(f"  {q:>6.1f}{int(keep.sum()):>9,}"
                  f"{is_end[keep].mean():>9.4f}{r:>10.3f}{m3:>9.4f}{z:>8.2f}")
            rows.append(dict(repair="mu_contrast_floor", policy=pol, knob=q,
                             n=int(keep.sum()),
                             rate=float(is_end[keep].mean()), mu_ratio=float(r),
                             m3=m3, sigma=z, decides=False))
    df = pd.DataFrame(rows)
    df.to_parquet(out / "repair_contrast_floor.parquet", index=False)
    return df


# --------------------------------------------------------------- section 3
def section3(nodes, l0, t_days, last_pos, pols, rng, n_shuffle, out):
    print("\n" + "=" * 72)
    print("SECTION 3 -- is it the OBJECT DEFINITION?  Every licensed cell.")
    print("=" * 72)
    print("  Blending is measured from the lineage itself: the fraction of")
    print("  nodes in a merge or a split.  Reported as a SURFACE -- no cell is")
    print("  named, and naming one on this table would be D4's shape.")
    rows = []
    for ts in ladder_sets():
        if ts["rotation_law"] != "howard" or ts["max_gap_frames"] != 2:
            continue
        nd = nodes.loc[nodes["set_tag"] == set_tag(ts)]
        if not len(nd):
            continue
        pos = nd["pos"].to_numpy(np.int64)
        mu = nd["mu_centroid"].to_numpy(float)
        cmd = grid.lon_delta(nd["lon"].to_numpy(float), l0[pos])
        blend = float((nd["in_merge"].to_numpy(bool)
                       | nd["in_split"].to_numpy(bool)).mean())
        for pol in pols:
            is_end = _ends(nd, pol, last_pos)
            m3, z = _shuffle_sigma(cmd, is_end, pos, t_days, rng, n_shuffle)
            rows.append(dict(detector=ts["detector"], rung=float(ts["rung"]),
                             area=float(ts["min_area_deg2"]), policy=pol,
                             n=len(nd), blending=blend,
                             rate=float(is_end.mean()),
                             mu_ratio=float(_mu_ratio(mu, is_end)),
                             m3=m3, sigma=z, decides=False))
    df = pd.DataFrame(rows)
    for pol in pols:
        d = df.query("policy == @pol").sort_values(["detector", "rung", "area"])
        print(f"\n  --- {pol} ---")
        print(f"  {'det':>9}{'rung':>6}{'area':>6}{'N':>9}{'blend':>8}"
              f"{'rate':>8}{'mu-rat':>8}{'m3 amp':>9}{'sigma':>8}")
        for r in d.itertuples():
            print(f"  {r.detector:>9}{r.rung:>6.1f}{r.area:>6.0f}{r.n:>9,}"
                  f"{r.blending:>8.3f}{r.rate:>8.4f}{r.mu_ratio:>8.3f}"
                  f"{r.m3:>9.4f}{r.sigma:>8.2f}")
        c1 = d[["blending", "mu_ratio"]].corr().iloc[0, 1]
        c2 = d[["blending", "m3"]].corr().iloc[0, 1]
        print(f"      corr(blending, mu_ratio) {c1:+.3f}"
              f"      corr(blending, m3) {c2:+.3f}")
    df.to_parquet(out / "cell_ladder.parquet", index=False)
    return df


# --------------------------------------------------------------- section 4
def section4(nodes, l0, t_days, last_pos, pols, sets, rng,
             n_shuffle, n_draws, out):
    print("\n" + "=" * 72)
    print("SECTION 4 -- IS THE GATE A COUNTING STATISTIC?")
    print("=" * 72)
    print("  W4's caveat (1), applied to W10's own gate: the baseline is")
    print("  subsampled with the RULE HELD FIXED, and amplitude and")
    print("  significance are read apart.  A control on my registration.")
    nb = nodes.loc[nodes["set_tag"] == set_tag(sets["baseline_1.9x15"])]
    na = nodes.loc[nodes["set_tag"] == set_tag(sets["adaptive_3.0x15"])]
    pb = nb["pos"].to_numpy(np.int64)
    cb = grid.lon_delta(nb["lon"].to_numpy(float), l0[pb])
    pa = na["pos"].to_numpy(np.int64)
    ca = grid.lon_delta(na["lon"].to_numpy(float), l0[pa])
    rows = []
    for pol in pols:
        ib = _ends(nb, pol, last_pos)
        ia = _ends(na, pol, last_pos)
        m3a, za = _shuffle_sigma(ca, ia, pa, t_days, rng, n_shuffle)
        print(f"\n  --- {pol} ---")
        print(f"  {'set':>22}{'N':>9}{'deaths':>8}{'m3 amp':>9}"
              f"{'sigma':>8}{'sd':>7}{'pass%':>7}")
        print(f"  {'PROMOTED (headline)':>22}{len(ca):>9,}{int(ia.sum()):>8,}"
              f"{m3a:>9.4f}{za:>8.2f}{'-':>7}{'-':>7}")
        rows.append(dict(policy=pol, which="promoted_full", frac=1.0,
                         n=len(ca), deaths=int(ia.sum()), m3=m3a, sigma=za,
                         sigma_sd=0.0, pass_rate=float(za < 3.0),
                         decides=False))
        for frac in FRAC_LADDER:
            k = int(round(len(cb) * frac))
            if frac >= 1.0:
                m, z = _shuffle_sigma(cb, ib, pb, t_days, rng, n_shuffle)
                ms, zs = np.array([m]), np.array([z])
            else:
                ms, zs = [], []
                for _ in range(int(n_draws)):
                    s = rng.choice(len(cb), k, replace=False)
                    m, z = _shuffle_sigma(cb[s], ib[s], pb[s], t_days, rng,
                                          max(int(n_shuffle) // 2, 50))
                    ms.append(m)
                    zs.append(z)
                ms, zs = np.array(ms), np.array(zs)
            lab = "baseline FULL" if frac >= 1.0 else f"baseline x{frac:.2f}"
            print(f"  {lab:>22}{k:>9,}{int(ib.sum() * frac):>8,}"
                  f"{ms.mean():>9.4f}{zs.mean():>8.2f}"
                  f"{zs.std():>7.2f}{100 * np.mean(zs < 3.0):>6.0f}%")
            rows.append(dict(policy=pol, which="baseline_subsample",
                             frac=float(frac), n=k,
                             deaths=int(ib.sum() * frac), m3=float(ms.mean()),
                             sigma=float(zs.mean()), sigma_sd=float(zs.std()),
                             pass_rate=float(np.mean(zs < 3.0)),
                             decides=False))
        sub = pd.DataFrame([r for r in rows
                            if r["policy"] == pol
                            and r["which"] == "baseline_subsample"])
        amp = sub["m3"]
        cc = np.corrcoef(np.sqrt(sub["deaths"]), sub["sigma"])[0, 1]
        print(f"      amplitude across the sweep {amp.min():.4f}-{amp.max():.4f}"
              f"  (spread {100 * (amp.max() / amp.min() - 1):.0f}%)")
        print(f"      sigma {sub['sigma'].max():.2f} -> {sub['sigma'].min():.2f}"
              f"      corr(sqrt(deaths), sigma) = {cc:+.4f}")
    df = pd.DataFrame(rows)
    df.to_parquet(out / "counting_control.parquet", index=False)
    return df


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n-shuffle", type=int, default=400)
    ap.add_argument("--n-draws", type=int, default=30,
                    help="subsample draws per fraction in section 4")
    ap.add_argument("--seed", type=int, default=20261216)
    a = ap.parse_args()

    rng = np.random.default_rng(a.seed)
    out = probe_dir()
    frames, l0, t_days = l0_and_time()
    last_pos = int(len(frames) - 1)
    nodes = pd.read_parquet(nodes_path())
    trkr = tracker()
    pols = (str(trkr["identity_policy"]), str(trkr["identity_alternate"]))
    sets = {f"{s['detector']}_{s['rung']}x{int(s['min_area_deg2'])}": s
            for s in ladder_sets()
            if s["rotation_law"] == "howard" and s["max_gap_frames"] == 2}

    print("DIAGNOSTIC: can the baseline's mu-dependent death rate be fixed?")
    print(f"  shuffles {a.n_shuffle}   subsample draws {a.n_draws}"
          f"   seed {a.seed}")
    print("  SELECTS NOTHING.  No cell is named, no threshold is written,")
    print("  max_sigma is not touched and the headline set is not moved.")

    d0 = section0(nodes, l0, t_days, last_pos, pols, sets, out)
    d1 = section1(nodes, l0, t_days, last_pos, pols, rng, a.n_shuffle, out)
    d2 = section2(nodes, l0, t_days, last_pos, pols, sets, rng,
                  a.n_shuffle, out)
    d3 = section3(nodes, l0, t_days, last_pos, pols, rng, a.n_shuffle, out)
    d4 = section4(nodes, l0, t_days, last_pos, pols, sets, rng,
                  a.n_shuffle, a.n_draws, out)

    write_manifest(out / "probe_mu_death.manifest.json", build_manifest(
        step="probe_mu_death", inputs=[nodes_path()],
        outputs=[out / "death_decomposition.parquet",
                 out / "repair_gap_horizon.parquet",
                 out / "repair_contrast_floor.parquet",
                 out / "cell_ladder.parquet",
                 out / "counting_control.parquet"],
        params=dict(n_shuffle=a.n_shuffle, n_draws=a.n_draws, seed=a.seed,
                    radius_deg=RADIUS_DEG, q_ladder=list(Q_LADDER),
                    frac_ladder=list(FRAC_LADDER), decides=False,
                    selects_nothing=True)))
    print(f"\n  wrote 5 tables to {out}")
    print("  DECIDES NOTHING: every row carries decides = False.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
