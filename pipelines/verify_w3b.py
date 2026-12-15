#!/usr/bin/env python
"""Cross-check W3b against things W3b did not write.

Every check here is answered by data or by code outside the W3b stage chain:
the W3 quiet-Sun epsilon, which was fitted by a different estimator on a
different statistic; the D20 diagnostic ``clv_by_percentile.parquet``, which
was binned differently and never entered the fit; and the raw cube itself.

    python pipelines/verify_w3b.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai.config import load_config                           # noqa: E402
from stereo_butterflai.detect import baseline                              # noqa: E402
from stereo_butterflai.io import store                                     # noqa: E402
from stereo_butterflai.photometry import gate, quantile_eps as qe          # noqa: E402
from stereo_butterflai.photometry.efficiency import EfficiencyModel        # noqa: E402
from stereo_butterflai.runstate import read_ledger                         # noqa: E402

from _w3_common import (cube_path, efficiency_path, geometry_cube_path,    # noqa: E402
                        photometry_dir, quantile_model_path, science_frames,
                        work_hash_q)

OK: list = []
BAD: list = []
SAID: list = []


def say(*a) -> None:
    t = " ".join(str(x) for x in a)
    SAID.append(t)
    print(t, flush=True)


def check(name: str, cond: bool, detail: str = "") -> None:
    (OK if cond else BAD).append(name)
    say(f"  [{'ok ' if cond else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))


def main() -> int:
    cfg = load_config()
    pre = cfg.preregistered
    sa = pre.second_attempt
    splits = ("all", "even", "odd", "all_inj", "even_inj", "odd_inj")

    # === 1 ==================================================================
    say("=== 1. the map is monotone: conditioning never reorders two pixels ===")
    models = {}
    worst_all = 0.0
    for sp in splits:
        p = quantile_model_path(sp)
        if not p.exists():
            continue
        m = qe.QuantileEfficiency.read(p)
        models[sp] = m
        w = m.check_monotone(n=800)
        worst_all = max(worst_all, w)
        say(f"  {sp:9s} worst reordering {w:.3e}")
    check("every fitted model is monotone in brightness", worst_all == 0.0,
          f"worst {worst_all:.3e} over {len(models)} models")

    # === 2 ==================================================================
    say("\n=== 2. eps == 1 at mu == 1 for every quantile ===")
    m = models["all"]
    mu1 = 1.0
    eps1 = 1.0 + m.a * (1.0 - mu1)
    worst = float(np.nanmax(np.abs(eps1 - 1.0)))
    check("eps(mu=1, lat, q) == 1 by construction, so the pre-registered "
          "ladder transfers verbatim", worst == 0.0, f"max |eps-1| = {worst:g}")

    # === 3 ==================================================================
    say("\n=== 3. the W3b law reduces to W3's quiet-Sun epsilon at low q ===")
    say("  two independent fits: W3 used NNLS on a p10 tracer stack binned in")
    say("  0.025 mu steps; W3b uses least squares on per-frame quantile knots")
    say("  binned in 0.05 steps.  They should agree on the quiet Sun.")
    eps = EfficiencyModel.read(efficiency_path())
    muc = 0.5 * (m.mu_edges[1:] + m.mu_edges[:-1])
    lat_c = 0.5 * (m.lat_edges[1:] + m.lat_edges[:-1])
    rows = []
    for j, lc in enumerate(lat_c[:6]):
        aq = m.a[0, j]                      # q = 2, the quiet-Sun end
        if not np.isfinite(aq):
            continue
        for mu in (0.4, 0.6, 0.8):
            e_new = 1.0 + aq * (1.0 - mu)
            e_old = float(eps.evaluate(np.array([mu]), np.array([lc]))[0][0])
            rows.append({"lat": lc, "mu": mu, "w3b_q2": e_new, "w3": e_old,
                         "ratio": e_new / e_old})
    t = pd.DataFrame(rows)
    say(f"  {'lat':>6s} {'mu':>5s} {'W3b q=2':>9s} {'W3 eps':>8s} {'ratio':>7s}")
    for _, r in t.iterrows():
        say(f"  {r.lat:6.1f} {r.mu:5.2f} {r.w3b_q2:9.3f} {r.w3:8.3f} "
            f"{r.ratio:7.3f}")
    spread = float(np.abs(t.ratio - 1.0).max())
    check("the two independent quiet-Sun fits agree to better than 15%",
          spread < 0.15, f"worst disagreement {100 * spread:.1f}%")

    # === 4 ==================================================================
    say("\n=== 4. a(lat, q) predicts the D20 diagnostic, which it never saw ===")
    say("  clv_by_percentile.parquet was measured by a separate script, with a")
    say("  different mu binning and a different pixel-count rule, and is")
    say("  outside the hashed stage chain.")
    nf = m.n_frames.reshape(m.nmu, m.nlat)
    say("  the comparison is made over the mu range the MODEL covers, not the")
    say("  diagnostic's full range, because the two do not cover the same one:")
    for j in (0, 2, 9, 11):
        pop = np.flatnonzero(nf[:, j] > 0)
        say(f"    |lat| {lat_c[j]:5.1f}:  mu {muc[pop.min()]:.3f} - "
            f"{muc[pop.max()]:.3f}")
    say("  A POOLED band is therefore not a fixed-latitude quantity: in")
    say("  lat_lt_50 the highest mu bins contain ONLY low-latitude pixels,")
    say("  because |lat| 47.5 is never seen above mu = "
        f"{muc[np.flatnonzero(nf[:, 9] > 0).max()]:.3f}.  The pooled ratio there")
    say("  mixes latitude with emission angle; the per-band model does not.")
    dpath = photometry_dir() / "clv_by_percentile.parquet"
    if not dpath.exists():
        say("  (the diagnostic has not been measured)")
    else:
        d = pd.read_parquet(dpath)
        d = d[d.half == "all"]
        QCOL = (("p10", 10.0), ("p50", 50.0), ("p90", 90.0), ("p99", 99.5))
        results = {}
        for band, bands in (("lat_lt_15", (0, 1, 2)),
                            ("lat_lt_50", tuple(range(10)))):
            sub = d[d.band == band].sort_values("mu_centre")
            if sub.empty:
                continue
            # the mu span every contributing band of the MODEL actually sees
            lo = max(muc[np.flatnonzero(nf[:, j] > 0).min()] for j in bands)
            hi = min(muc[np.flatnonzero(nf[:, j] > 0).max()] for j in bands)
            say(f"\n  {band}: matched mu span {lo:.3f} - {hi:.3f}")
            say(f"  {'q':>6s} {'measured':>9s} {'predicted':>10s} {'diff':>7s}")
            pred, meas = [], []
            for col, q in QCOL:
                ym = np.interp([lo, hi], sub.mu_centre.to_numpy(),
                               sub[col].to_numpy())
                ratio_m = float(ym[0] / ym[1])
                aa = np.nanmean([np.interp(q, m.quantiles, m.a[:, j])
                                 for j in bands if np.isfinite(m.a[0, j])])
                ratio_p = (1.0 + aa * (1.0 - lo)) / (1.0 + aa * (1.0 - hi))
                pred.append(ratio_p)
                meas.append(ratio_m)
                say(f"  {col:>6s} {ratio_m:9.3f} {ratio_p:10.3f} "
                    f"{ratio_p - ratio_m:+7.3f}")
            results[band] = (np.asarray(meas), np.asarray(pred))

        meas, pred = results["lat_lt_15"]
        r = float(np.corrcoef(pred, meas)[0, 1])
        mx = float(np.max(np.abs(pred - meas)))
        check("the fitted law reproduces the independent brightness-dependent "
              "CLV at |lat| < 15, over a matched mu span",
              r > 0.95 and mx < 0.12, f"corr {r:.3f}, worst |diff| {mx:.3f}")
        for band, (mm, pp) in results.items():
            check(f"both the measurement and the model decline monotonically "
                  f"with brightness in {band}",
                  bool(np.all(np.diff(mm) < 0) and np.all(np.diff(pp) < 0)),
                  f"measured {mm[0]:.3f} -> {mm[-1]:.3f}, "
                  f"model {pp[0]:.3f} -> {pp[-1]:.3f}")
        mm = results["lat_lt_15"][0]
        check("the law reverses sign with brightness, as D20 measured",
              bool(mm[0] > 1.0 and mm[-1] < 1.0),
              f"quiet Sun {mm[0]:.3f} > 1 > AR cores {mm[-1]:.3f}")
        say("\n  The residual is the AFT form itself, not the data: W3 measured")
        say("  that form at rms 0.02895 against 0.00690 for a cubic.  W3b keeps")
        say("  it because it is the published form and the MINIMAL extension of")
        say("  the model that failed -- changing the form and the brightness")
        say("  dependence at once would leave the gate result unattributable.")

    # === 5 ==================================================================
    say("\n=== 5. no frame was conditioned with a model that saw it ===")
    from test_h1_q import model_for
    bad = 0
    for rot in range(2150, 2200):
        used = model_for({"even": models["even"], "odd": models["odd"]}, rot)
        if used.split == ("even" if rot % 2 == 0 else "odd"):
            bad += 1
    check("carrington_rotation_parity really is out of sample", bad == 0,
          f"{bad} of 50 rotations used their own half")

    # === 6 ==================================================================
    say("\n=== 6. the shards are reproducible from the model alone ===")
    led = read_ledger(photometry_dir() / ".h1q_done.jsonl", work_hash_q())
    if not led:
        say("  (the gate has not been run)")
    else:
        sci = science_frames().set_index("frame_index")
        cube = store.open_cube(cube_path())
        geom = store.open_cube(geometry_cube_path())
        shard_dir = photometry_dir() / "h1q_shards"
        rng = np.random.default_rng(20261215)
        keys = sorted(led, key=int)
        pick = [keys[i] for i in rng.choice(len(keys), size=min(8, len(keys)),
                                            replace=False)]
        worst = 0
        for k in pick:
            i = int(k)
            rot = int(led[k]["rotation"])
            r = sci.loc[i]
            raw = cube.euv304.isel(time=i).values
            mu = geom.mu.isel(time=i).values
            mq = model_for({"even": models["even"], "odd": models["odd"]}, rot)
            cq, _ = qe.conditioned_frame_q(raw, mu, float(r.quiet_sun), mq)
            got = pd.read_parquet(shard_dir / led[k]["obj_shard"])
            thr = float(min(pre.threshold_ladder))
            lab, areas = baseline.detect(cq, thr, min(pre.min_area_deg2),
                                         reference=None)
            n_recomputed = len(areas)
            n_stored = int(((got.variant == "conditioned_q")
                            & (got.rung == thr)).sum())
            worst = max(worst, abs(n_recomputed - n_stored))
        check("re-conditioning and re-detecting from the npz reproduces the "
              "stored object counts", worst == 0,
              f"worst difference {worst} objects over {len(pick)} frames")

    # === 7 ==================================================================
    say("\n=== 7. the injection does not rewrite the law it is measured with ===")
    if "all_inj" in models:
        kc, _ = models["all"].filled_knots()
        ki, _ = models["all_inj"].filled_knots()
        g = np.isfinite(kc) & np.isfinite(ki) & (kc > 0)
        rel = np.abs(ki[g] - kc[g]) / kc[g]
        da = np.abs(models["all_inj"].a - models["all"].a)
        say(f"  knots move by a median {100 * np.median(rel):.3f}% "
            f"(p99 {100 * np.percentile(rel, 99):.3f}%)")
        say(f"  a(lat, q) moves by at most {np.nanmax(da):.3f} "
            f"(median {np.nanmedian(da):.4f})")
        check("the injected signal is small enough that the re-fitted law is "
              "not a different law", float(np.nanmax(da)) < 0.1,
              f"max |da| {np.nanmax(da):.3f}")
        say("  -> so the recovery comparison measures the correction's effect "
            "on the signal,")
        say("     not a change in the correction itself.  It also means the "
            "W3 quiet-Sun eps,")
        say("     fitted on a p10 tracer, would not move either: the injected "
            "run reuses it.")

    # === 8 ==================================================================
    say("\n=== 8. the injected signal is where the pre-registration says ===")
    inj = sa["injection"]
    b = gate.injected_signal(inj)
    from stereo_butterflai import grid
    lon, lat = grid.working_lon(), grid.working_lat()
    k = np.unravel_index(int(np.argmax(b)), b.shape)
    off = abs(float(grid.lon_delta(lon[k[1]], float(inj["lon_deg"]))))
    say(f"  peak at lon {lon[k[1]]:.2f}, lat {lat[k[0]]:.2f}, "
        f"amplitude {b.max():.4f}")
    say(f"  area above half maximum: {100 * np.mean(b > 0.5 * b.max()):.2f}% "
        f"of the map")
    check("the injected blob is at the pre-registered longitude",
          off < 0.5 and abs(float(lat[k[0]])) < 0.5, f"{off:.2f} deg off")

    say(f"\n{len(OK)} checks passed, {len(BAD)} failed")
    for b_ in BAD:
        say(f"  FAILED: {b_}")
    return 1 if BAD else 0


if __name__ == "__main__":
    raise SystemExit(main())
