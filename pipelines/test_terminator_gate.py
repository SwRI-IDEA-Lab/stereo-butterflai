"""W10 stage 3: THE GATE.  Are track deaths locked to Earth's terminator?

THIS RUNS BEFORE ANY SURVIVAL RATE IS READ, AND IT CAN HALT W10.

The detector composites three observers through a winner rule that picks the
best emission angle per cell.  **It has no idea where Earth is.**  So the rate
at which tracks end must not depend on where the region sits relative to the
sub-Earth point.  If it does, Earth's viewpoint has leaked into the object
definition, every definition in stage 2 is confounded, and the honest result
is the gate -- a finding about what an object IS, never a licence to correct
it away.

NOT A FORMALITY.  W5 measured BIRTHS at m = 3 = 14.92% / 1.61 sigma in the
observer frame against all detections' 0.60% / 0.24 sigma.  Deaths have never
been looked at on this axis, and a death at the terminator is exactly what a
failed passage looks like.

TWO STATISTICS, BOTH REPORTED
-----------------------------
The quantity is the **per-detection death rate** in observer longitude:
``rate[b] = n_ends[b] / n_nodes[b]``.  A ratio, not a count -- which is
precisely why its significance may not come from a Poisson floor.  That floor
is the sd of a COUNT, and applied to a mean it returned 0.015 sigma for a 7%
modulation, quietly and in the reassuring direction (defect D30).

* ``end_rate_ratio`` -- the death rate in the terminator band over the death
  rate everywhere else.  Directly interpretable: 1.0 is no effect.
* ``m3_share`` -- the m = 3 amplitude over the mean of ``rate[b]``,
  comparable to W5's births.

Significance comes from a **within-rotation shuffle**: the ``is_end`` labels
are permuted among the nodes of the same Carrington rotation, which preserves
both the per-rotation death count and the longitude distribution of the
detections and destroys only the association between them.  That is W6's
leakage null, which ``check_leakage_null.py`` validated at 0.0380 against a
nominal 0.0500.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai import grid                                      # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest  # noqa: E402

from _w5_common import nodes_path                                       # noqa: E402
from _w10_common import (gate_path, l0_and_time, measured_sets,         # noqa: E402
                         set_tag, survival, tracker, wedge_positions,
                         work_hash_survival)

#: Observer-longitude bins, degrees.  10 deg is ~1.5 frames of L0 motion
#: (6.58 deg per 12 h step), so the terminator band is resolved without
#: being so narrow that the per-bin counts become noise.
BIN_DEG = 10.0


def _profile(cmd: np.ndarray, is_end: np.ndarray):
    """Per-detection death rate over observer longitude, and its m = 3 share."""
    edges = np.arange(-180.0, 180.0 + BIN_DEG, BIN_DEG)
    n_all, _ = np.histogram(cmd, bins=edges)
    n_end, _ = np.histogram(cmd[is_end], bins=edges)
    with np.errstate(invalid="ignore", divide="ignore"):
        rate = np.where(n_all > 0, n_end / np.maximum(n_all, 1), np.nan)
    ok = n_all > 0
    centres = 0.5 * (edges[:-1] + edges[1:])
    mean = float(np.nanmean(rate[ok])) if ok.any() else np.nan
    # m = 3 in OBSERVER longitude, the H1 morphology.
    th = np.deg2rad(centres[ok]) * 3.0
    amp = 2.0 * np.abs(np.nanmean(rate[ok] * np.exp(1j * th)))
    m3 = float(amp / mean) if mean and np.isfinite(mean) else np.nan
    return rate, n_all, n_end, centres, mean, m3


def _terminator_ratio(cmd, is_end, half, band):
    """Death rate inside the terminator band over the rate outside it."""
    d = np.abs(np.abs(cmd) - float(half))
    inb = d <= float(band)
    if not inb.any() or not (~inb).any():
        return np.nan
    r_in = float(is_end[inb].mean())
    r_out = float(is_end[~inb].mean())
    return float(r_in / r_out) if r_out > 0 else np.nan


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n-shuffle", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=20261216)
    a = ap.parse_args()

    sv, trkr = survival(), tracker()
    g = sv["terminator_gate"]
    if not (g.get("enforced") and g.get("halts_w10")):
        raise SystemExit("the terminator gate is registered as enforced and "
                         "halting; config says otherwise")
    whash = work_hash_survival()
    half = float(trkr["near_side_half_angle_deg"])
    band = 1.5 * 360.0 / 27.2753          # ~1.5 frames of L0 motion, deg
    policies = (str(trkr["identity_policy"]), str(trkr["identity_alternate"]))
    max_sigma = float(g["max_sigma"])
    rng = np.random.default_rng(a.seed)

    print("W10 stage 3: THE TERMINATOR GATE -- and it can halt W10")
    print(f"  work hash   {whash[:16]}")
    print(f"  statistic   per-detection DEATH RATE in observer longitude")
    print(f"  null        {g['significance_from']}  "
          f"(never a Poisson floor -- D30)")
    print(f"  halt at     |sigma| > {max_sigma:g} on either statistic")
    print(f"  terminator band  ||cmd| - {half:g}| <= {band:.2f} deg\n")

    frames, l0, t_days = l0_and_time()
    wedge = wedge_positions(frames)
    allnodes = pd.read_parquet(nodes_path())
    last_pos = int(len(frames) - 1)

    rows, profiles = [], []
    for ts in measured_sets():
        tag = set_tag(ts)
        nd = allnodes.loc[allnodes["set_tag"] == tag]
        if not len(nd):
            continue
        for pol in policies:
            for drop_wedge in (False, True):
                sub = nd
                if drop_wedge:
                    sub = sub.loc[~sub["pos"].isin(list(wedge))]
                pos = sub["pos"].to_numpy(dtype=np.int64)
                tid = sub[f"track_id_{pol}"].to_numpy()
                cmd = grid.lon_delta(sub["lon"].to_numpy(dtype=float), l0[pos])

                # A track END is its last node.  Tracks truncated by the end
                # of the series did not die; they ran out of data.
                lastp = pd.Series(pos).groupby(tid).transform("max").to_numpy()
                is_end = (pos == lastp) & (pos < last_pos)

                rate, n_all, n_end, centres, mean, m3 = _profile(cmd, is_end)
                ratio = _terminator_ratio(cmd, is_end, half, band)

                # ---- the within-rotation shuffle -----------------------
                # Permute WHICH nodes are ends inside each rotation: the
                # per-rotation death count and the longitude distribution
                # of detections are both preserved, and only the link
                # between them is destroyed.
                rot = (t_days[pos] / 27.2753).astype(np.int64)
                order = np.argsort(rot, kind="stable")
                bounds = np.flatnonzero(np.diff(rot[order])) + 1
                groups = np.split(order, bounds)
                nm3, nratio = np.empty(a.n_shuffle), np.empty(a.n_shuffle)
                for s in range(a.n_shuffle):
                    sh = is_end.copy()
                    for gi in groups:
                        sh[gi] = rng.permutation(is_end[gi])
                    nm3[s] = _profile(cmd, sh)[5]
                    nratio[s] = _terminator_ratio(cmd, sh, half, band)
                z_m3 = (m3 - np.nanmean(nm3)) / max(np.nanstd(nm3), 1e-12)
                z_r = (ratio - np.nanmean(nratio)) / max(np.nanstd(nratio), 1e-12)

                # WHY, not just whether.  The death rate's dependence on
                # the WINNING observer's emission angle is the mechanism a
                # viewpoint leak would act through: the composite's three
                # observers move over 3.6 years, so a mu-dependent death
                # rate becomes a wandering multi-lobed modulation in
                # observer longitude.  Reported with the verdict, because a
                # gate that says only "fail" cannot be acted on.
                mu = sub["mu_centroid"].to_numpy(dtype=float)
                lo_mu, hi_mu = mu < 0.5, mu >= 0.9
                r_lo = float(is_end[lo_mu].mean()) if lo_mu.any() else np.nan
                r_hi = float(is_end[hi_mu].mean()) if hi_mu.any() else np.nan

                rows.append({
                    "death_rate_mu_lt_0p5": r_lo,
                    "death_rate_mu_ge_0p9": r_hi,
                    "mu_death_ratio": (r_lo / r_hi) if r_hi else np.nan,
                    "set_tag": tag, "policy": pol,
                    "excludes_wedge_frames": drop_wedge,
                    "n_nodes": int(len(sub)), "n_ends": int(is_end.sum()),
                    "mean_death_rate": mean,
                    "end_rate_ratio": ratio, "sigma_end_rate_ratio": float(z_r),
                    "m3_share": m3, "sigma_m3_share": float(z_m3),
                    "max_sigma": max_sigma,
                    "passes": bool(abs(z_r) <= max_sigma
                                   and abs(z_m3) <= max_sigma),
                })
                if not drop_wedge:
                    profiles.append(pd.DataFrame({
                        "set_tag": tag, "policy": pol,
                        "cmd_centre_deg": centres, "n_nodes": n_all,
                        "n_ends": n_end, "death_rate": rate}))

    res = pd.DataFrame(rows)
    print(f"  {'set':<34}{'policy':<17}{'wedge':<7}"
          f"{'ratio':>8}{'sig':>7}{'m3':>8}{'sig':>7}  verdict")
    for r in res.itertuples(index=False):
        print(f"  {r.set_tag:<34}{r.policy:<17}"
              f"{'drop' if r.excludes_wedge_frames else 'keep':<7}"
              f"{r.end_rate_ratio:>8.4f}{r.sigma_end_rate_ratio:>7.2f}"
              f"{r.m3_share:>8.4f}{r.sigma_m3_share:>7.2f}"
              f"  {'PASS' if r.passes else 'FAIL'}")

    print("\n  THE MECHANISM: death rate against the WINNING observer's mu.")
    print("  A mu-dependent death rate is how a viewpoint leak acts -- the")
    print("  three observers move over 3.6 years, so it becomes a WANDERING")
    print("  multi-lobed modulation in observer longitude, not a fixed one.")
    print(f"  {'set':<34}{'policy':<17}{'mu<0.5':>9}{'mu>=0.9':>9}{'ratio':>8}")
    for r in res.loc[~res.excludes_wedge_frames].itertuples(index=False):
        print(f"  {r.set_tag:<34}{r.policy:<17}"
              f"{r.death_rate_mu_lt_0p5:>9.4f}{r.death_rate_mu_ge_0p9:>9.4f}"
              f"{r.mu_death_ratio:>8.3f}")

    p = gate_path()
    res.to_parquet(p, index=False)
    pd.concat(profiles, ignore_index=True).to_parquet(
        p.with_name("terminator_profile_w10.parquet"), index=False)
    write_manifest(p.with_suffix(".manifest.json"), build_manifest(
        step="W10", inputs=[nodes_path()], outputs=[p],
        params={"survival_section_hash": whash, "n_shuffle": int(a.n_shuffle),
                "seed": int(a.seed), "max_sigma": max_sigma,
                "band_deg": band, "bin_deg": BIN_DEG,
                "all_pass": bool(res["passes"].all()),
                "note": "The per-detection DEATH RATE in observer longitude. "
                        "A ratio, not a count, so significance comes from a "
                        "within-rotation shuffle and never a Poisson floor "
                        "(defect D30)."}))

    print(f"\n  wrote {p}")
    if not bool(res["passes"].all()):
        print("\n  *** THE GATE FAILS.  Deaths are locked to Earth's")
        print("  *** terminator, so the viewpoint has leaked into the object")
        print("  *** definition and no survival rate is interpretable.")
        print("  *** W10 HALTS.  This is the result, and it is published.")
        return 1
    print("\n  THE GATE PASSES on every cell: deaths are not terminator-")
    print("  locked, so a survival rate measured across the passage is not")
    print("  measuring Earth's viewpoint.  Stage 2 may proceed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
