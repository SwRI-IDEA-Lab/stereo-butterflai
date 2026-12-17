#!/usr/bin/env python
"""Saddle depths between an object's OWN persistent maxima -- no KMAS at all.

The measurement the re-registered splitting rule is calibrated on
(`docs/plans/splitting_rule.md`, `preregistered.splitting`).  The first
version placed apertures at sunspot-group positions and had to be deployed
between maxima; this one seeds on the maxima, so the calibrated and the
deployed statistic are **one object** and there is no transfer to check.

**KMAS IS NOT READ HERE AT ALL.**  Not for the seeds, not for the control,
not for the threshold.  Every pair below is defined by the EUV detector's
own label map and the field's own topology -- and maxima exist on the FAR
SIDE, where sunspot positions do not.  That is the point of the
re-registration, not a side effect of it.

TWO CLASSES, ONE STATISTIC.

* **within** -- two persistent maxima inside ONE detected object.  These are
  the candidate splits.
* **cross** -- two persistent maxima in DIFFERENT objects on the same frame.
  These are known-separate by the detector's own connectivity, and they are
  what the threshold is calibrated on.

Outside the hashed stage chain; writes one parquet; read only by
`calibrate_splitting_rule.py`.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from stereo_butterflai import grid, resources                     # noqa: E402
from stereo_butterflai.config import load_config                  # noqa: E402
from stereo_butterflai.detect import baseline, topology           # noqa: E402
from stereo_butterflai.io import store                            # noqa: E402

from _w3_common import geometry_cube_path, science_frames         # noqa: E402
from _w4_common import condq_cube_path                            # noqa: E402
from _w5_common import cells_for_cube, label_cube_path            # noqa: E402
from _w6b_common import probe_dir                                 # noqa: E402

SWEEP_LAT = 70.0
MAX_WITHIN_PER_OBJ = 15      # a 6-maxima object asserts 15 pairs; cap there
MAX_CROSS_PER_FRAME = 400
CROSS_MAX_SEP_DEG = 70.0     # past the matching range; nothing is gained
OUT = "maxima_pairs.parquet"

_G: dict = {}


def _init(det: str, cell: int):
    _G["contrast"] = store.open_cube(condq_cube_path("parity")).contrast
    _G["mu"] = store.open_cube(geometry_cube_path()).mu
    _G["labels"] = store.open_cube(label_cube_path(det, "parity")).labels
    _G["cell"] = cell
    _G["band"] = np.broadcast_to(
        (np.abs(grid.working_lat()) <= SWEEP_LAT)[:, None],
        (grid.WORKING_NLAT, grid.WORKING_NLON)).copy()
    resources.apply_thread_limits(1)


def _pct_fn(field: np.ndarray, band: np.ndarray):
    """A within-frame percentile.  The ONLY form of a depth that transfers."""
    v = np.sort(field[band][np.isfinite(field[band])])
    n = v.size

    def pct(x: float) -> float:
        if n == 0 or not np.isfinite(x):
            return float("nan")
        return float(100.0 * np.searchsorted(v, x, side="right") / n)
    return pct


def _sep(lon_a, lat_a, lon_b, lat_b) -> float:
    dlon = np.radians(grid.lon_delta(lon_a, lon_b))
    a, b = np.radians(lat_a), np.radians(lat_b)
    return float(np.degrees(np.arccos(np.clip(
        np.sin(a) * np.sin(b) + np.cos(a) * np.cos(b) * np.cos(dlon),
        -1.0, 1.0))))


def frame_pairs(fi: int, pos: int, persist_q: float, min_sep: float,
                seed: int) -> list[dict]:
    """Every within- and cross-object maxima pair this frame offers."""
    field = _G["contrast"].isel(time=fi).values.astype(float)
    mu = _G["mu"].isel(time=fi).values.astype(float)
    # The label cube is indexed by POSITION in the science-frame table
    # (2446), the contrast and geometry cubes by `frame_index` (2928).
    # Conflating them silently reads a different day's labels.
    lab = _G["labels"].isel(time=pos, cell=_G["cell"]).values
    band = _G["band"]
    quiet = baseline.threshold_level(field, 1.0, reference=None)
    pct = _pct_fn(field, band)
    rng = np.random.default_rng(seed)
    floor = persist_q * quiet

    # ---- the seeds: persistent maxima, found INSIDE each object's own
    # footprint.  D27: a stored label map is enumerated by the labels that
    # actually have pixels, never 1..max.
    present = np.unique(lab)
    present = present[present > 0]
    seeds, owner_label = [], []
    for L in present:
        foot = lab == L
        if foot.sum() < 4:
            continue
        sw = topology.analyse(field, foot, [])
        for m in sw.maxima:
            if not np.isfinite(m["persistence"]) or m["persistence"] < floor:
                continue
            i, j = np.unravel_index(int(m["peak"]), field.shape)
            seeds.append((int(i), int(j)))
            owner_label.append(int(L))
    if len(seeds) < 2:
        return []

    lons = grid.working_lon()[[j for _, j in seeds]]
    lats = grid.working_lat()[[i for i, _ in seeds]]
    vals = np.array([field[i, j] for i, j in seeds], dtype=float)
    owner_label = np.asarray(owner_label)

    # ---- one band sweep, seeded on the maxima.  The band, not the
    # footprint: a CROSS-object pair is connected only through quiet Sun, so
    # a footprint-restricted sweep could never find their saddle.
    sw = topology.analyse(field, band, seeds)

    def row(a: int, b: int, klass: str) -> dict | None:
        p = sw.pair(a, b, field)
        bot = p["bottleneck_seed"]
        if not np.isfinite(bot):
            return None
        return {"frame_index": fi, "pos": pos, "klass": klass,
                "label_a": int(owner_label[a]), "label_b": int(owner_label[b]),
                "quiet_level": quiet,
                "value_a": vals[a], "value_b": vals[b],
                "bottleneck": bot, "bottleneck_pct": pct(bot),
                "depth_maxima": min(vals[a], vals[b]) - bot,
                "depth_maxima_pct": (pct(min(vals[a], vals[b])) - pct(bot)),
                "same_peak": bool(p["same_peak"]),
                "sep_deg": _sep(lons[a], lats[a], lons[b], lats[b]),
                "mu_a": float(mu[seeds[a][0], seeds[a][1]]),
                "mu_b": float(mu[seeds[b][0], seeds[b][1]]),
                "n_seeds_frame": len(seeds)}

    out = []
    # ---- within: the candidate splits
    for L in np.unique(owner_label):
        w = np.flatnonzero(owner_label == L)
        if w.size < 2:
            continue
        cand = [(a, b) for ii, a in enumerate(w) for b in w[ii + 1:]
                if _sep(lons[a], lats[a], lons[b], lats[b]) >= min_sep]
        if len(cand) > MAX_WITHIN_PER_OBJ:
            cand = [cand[k] for k in
                    rng.choice(len(cand), MAX_WITHIN_PER_OBJ, replace=False)]
        for a, b in cand:
            r = row(a, b, "within")
            if r:
                out.append(r)
    # ---- cross: known-separate by the detector's OWN connectivity
    cand = []
    for a in range(len(seeds)):
        for b in range(a + 1, len(seeds)):
            if owner_label[a] == owner_label[b]:
                continue
            s = _sep(lons[a], lats[a], lons[b], lats[b])
            if min_sep <= s <= CROSS_MAX_SEP_DEG:
                cand.append((a, b))
    if len(cand) > MAX_CROSS_PER_FRAME:
        cand = [cand[k] for k in
                rng.choice(len(cand), MAX_CROSS_PER_FRAME, replace=False)]
    for a, b in cand:
        r = row(a, b, "cross")
        if r:
            out.append(r)
    return out


def _chunk(args):
    fis, poss, det, cell, persist_q, min_sep, seed0 = args
    if "contrast" not in _G:
        _init(det, cell)
    out = []
    for fi, pos in zip(fis, poss):
        out.extend(frame_pairs(int(fi), int(pos), persist_q, min_sep,
                               seed0 + int(pos)))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--frames", type=int, default=400,
                    help="evenly spaced across the window; 0 = all")
    ap.add_argument("--workers", type=int, default=0)
    a = ap.parse_args()

    cfg = load_config()
    reg = cfg.preregistered.splitting
    tag = reg["track_set"]
    det = "adaptive" if tag.startswith("adaptive") else "baseline"
    prim = cfg.preregistered.detection["primary"] if det == "baseline" \
        else cfg.preregistered.promotion["primary"]
    key = (float(prim["rung"]), float(prim["min_area_deg2"]))
    cell = cells_for_cube(det).index(key)

    print("MAXIMA-SEEDED SADDLE DEPTHS -- the re-registered statistic")
    print("  KMAS IS NOT READ.  Seeds, control and threshold are all EUV.")
    print(f"  track set    {tag}  (detector {det}, cell index {cell} = "
          f"{key[0]}x / {key[1]} deg2)")
    print(f"  statistic    {reg['statistic']}")
    print(f"  seeds        persistence >= {reg['seed_persistence_quiet']} x "
          f"the frame's quiet Sun, inside the object's OWN footprint")
    print(f"  min sep      {reg['seed_min_sep_deg']} deg")

    sci = science_frames().reset_index(drop=True)
    pos_all = np.arange(len(sci))
    # The one-observer frames go out BEFORE the sample is drawn.  A wedge of
    # longitude is unobserved there (D14 as NaN, D15 as finite near-zero
    # noise), so a saddle measured across it is a saddle in the gap.
    keep = ~sci.one_observer.to_numpy(dtype=bool) if "one_observer" in sci \
        else np.ones(len(sci), dtype=bool)
    pos_all = pos_all[keep]
    fi_all = sci.frame_index.to_numpy(dtype=int)[keep]
    if a.frames and a.frames < len(pos_all):
        take = np.unique(np.linspace(0, len(pos_all) - 1,
                                     a.frames).round().astype(int))
        pos_all, fi_all = pos_all[take], fi_all[take]
    idx, poss = fi_all, pos_all
    print(f"  frames       {len(idx)} of {int(keep.sum())} two-observer "
          f"science frames, evenly spaced")

    nw = resources.worker_count(a.workers or None)
    chunks = [(idx[k::nw], poss[k::nw], det, cell,
               float(reg["seed_persistence_quiet"]),
               float(reg["seed_min_sep_deg"]), int(reg["seed"]))
              for k in range(nw)]
    print(f"  workers      {nw}", flush=True)

    import multiprocessing as mp
    rows: list[dict] = []
    with mp.get_context("spawn").Pool(nw) as pool:
        for k, part in enumerate(pool.imap_unordered(_chunk, chunks)):
            rows.extend(part)
            print(f"    chunk {k + 1}/{nw}: {len(rows)} rows", flush=True)

    df = pd.DataFrame(rows)
    df.to_parquet(probe_dir() / OUT, index=False)
    print(f"\n  {len(df)} pairs: "
          f"{df.klass.value_counts().to_dict() if len(df) else '{}'}")
    if len(df):
        for k, g in df.groupby("klass"):
            v = g.depth_maxima_pct.dropna()
            print(f"  {k:7s} n={len(g):6d}  depth_pct p05 "
                  f"{np.percentile(v, 5):6.2f}  median "
                  f"{np.median(v):6.2f}  sep median {g.sep_deg.median():5.2f}")
    print(f"\n-> {probe_dir() / OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
