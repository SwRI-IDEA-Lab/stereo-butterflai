#!/usr/bin/env python
"""Arm B at a 6-hour cadence, on the PNG series.

    python pipelines/probe_splitting_cadence.py
    python pipelines/probe_splitting_cadence.py --runs 200    # a quick look

THE QUESTION.  The published Arm B found no asynchrony between the two
apertures of a blended pair: 0.21 sigma against its own epoch-shuffle null at
a 12-hour cadence.  OUTLINE records that EUV brightening lags photospheric
emergence by <= 12 h here, so a 12-hour sample puts 2-4 frames on a rise and
the null result could be a sampling result.  The 6-hourly PNG series doubles
the cadence.  Does the extra sampling reveal asynchrony that 12 hours misses?

THE CONFOUND, AND THE DESIGN THAT REMOVES IT.  The 6-hourly PNGs are the NRL
composite; the 12-hourly FITS are the JPL one.  Comparing 6-hour PNG against
12-hour FITS would confound **cadence** with **product** and could not
answer the question asked.  So three samplings are measured, all with the
SAME estimator -- ``probe_splitting_signals.arm_b``, imported, not
reimplemented, so a difference in the answer cannot be a difference in code:

    fits12   the science frames, the published sampling
    png6     every 6-hourly PNG epoch in each run's window
    png12    png6 DECIMATED to the epochs nearest 00 and 12 UT

``png6`` against ``png12`` is the cadence effect with the product held fixed.
``png12`` against ``fits12`` is the product effect with the cadence held
fixed, and it is the gate.

THE SERIES IS A WITHIN-FRAME PERCENTILE, IN EVERY ARM.  A PNG is byte-scaled
with an unknown per-frame mapping, so its raw index is not comparable across
epochs and no amount of care makes it so.  The aperture's rank within the
|lat| <= 70 band IS comparable: it asks how bright this spot is relative to
the rest of the Sun at that moment, which is a well-defined history and one
that happens to absorb hazard H2's 373 -> 215 DN/s drift for free.  The FITS
arm is **re-measured in the same units** rather than quoted from the
published run, for the same reason: comparing a percentile series with a
contrast series would make the units a fourth variable.  What the transform
itself costs is reported as its own line -- ``fits12`` in contrast against
``fits12`` in percentile -- because if the rank transform moves Arm B's
answer, then the PNG arm is not measuring the published quantity whatever
the PNG does.

WHAT THIS IS NOT.  A diagnostic, outside the hashed stage chain, with
``probe_fragmentation.py``'s standing.  It registers nothing, keys on
nothing, and ``config/project.yaml`` is untouched.  It implements no
splitting rule and **selects nothing**: a rule chosen by minimising blending
would be a rule chosen by a near-side, observer-locked statistic, which is
hard rule 8 and PI decision D4.  No rotation law is fitted or applied
(hard rules 7 and 15).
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

from stereo_butterflai import grid, provenance, resources               # noqa: E402
from stereo_butterflai.detect import apertures                          # noqa: E402
from stereo_butterflai.geometry import emission, ephemeris              # noqa: E402
from stereo_butterflai.io import png_map                                # noqa: E402

from _w3_common import science_frames                                   # noqa: E402
from _w6_common import links_path                                       # noqa: E402
from _w6b_common import (APERTURE_DEG, png_dir, probe_dir, probe_sets,  # noqa: E402
                         tag_of)

import probe_splitting_signals as PS                                    # noqa: E402

#: THE GATE, STATED BEFORE IT IS RUN.  The same two floors Arm D's gate used,
#: for the same reason and on the same kind of quantity: a rank agreement
#: between the two paths, and an agreement on an ordering.  They are not
#: re-derived here -- reusing a floor that was fixed before a different run is
#: the only way a floor stays a floor rather than a description of what came
#: out.
GATE_MIN_RHO = 0.60
GATE_MIN_ORDER_AGREE = 0.80
GATE_MAX_DT_H = 3.0
GATE_MIN_N = 100

#: A PNG epoch is refused above this no-coverage fraction.  The analogue of
#: D14 / D15 for this product: 377 frames carry a wedge the compositor had no
#: observer for, and a saddle or an aperture measured across one is measured
#: in the gap.  Refused, counted, and never silently included.
MAX_NO_COVERAGE = 0.10

#: An aperture must have this fraction of its own cells covered before it
#: reports a value.  Passed to BOTH the PNG and the re-measured FITS arm, so
#: the three samplings differ in cadence and product and in nothing else.
MIN_APERTURE_COVER = 0.5

#: The 12-hour slots the FITS product occupies, and the tolerance for calling
#: a PNG epoch one of them.
DECIMATE_HOURS = (0.0, 12.0)
DECIMATE_TOL_H = 3.0

_G: dict = {}


# ----------------------------------------------------------------- workers
def _init_png(apers_by_pos: dict, states: dict, band_lat: float):
    lat = grid.working_lat()
    # Broadcast to 2-D, not left as a column: a (450, 1) mask indexes a
    # (450, 900) field along the wrong axis and raises -- which is the good
    # case.  The bad case is a mask that happens to broadcast.
    _G["band"] = np.broadcast_to((np.abs(lat) <= band_lat)[:, None],
                                 (lat.size, grid.working_lon().size)).copy()
    _G["apers"] = apers_by_pos
    _G["states"] = states


def _mu_at(pos: int, lon: float, lat: float) -> float:
    """cos(emission angle) to the BEST observer, at one point, at one time.

    From SPICE, through the same two functions W2's geometry cube is built
    from.  The 06 and 18 UT PNG epochs have no cube slice -- that is the
    point of the arm -- so the geometry is computed rather than looked up,
    and it is computed by ``geometry.emission``, never by a second copy of
    the formula.
    """
    best = -np.inf
    for lon_o, lat_o, r in _G["states"][pos]:
        if not np.isfinite([lon_o, lat_o, r]).all():
            continue
        rho = emission.cos_heliocentric(lon_o, lat_o,
                                        lon=np.array([lon]),
                                        lat=np.array([lat]))
        m = float(emission.mu_from_rho(rho, r)[0, 0])
        best = max(best, m)
    return best if np.isfinite(best) else float("nan")


def _png_chunk(args):
    """One chunk of PNG epochs -> their aperture rows."""
    positions, paths = args
    out = []
    band = _G["band"]
    for pos in positions:
        try:
            dec = png_map.decode(paths[pos])
        except Exception:                                     # noqa: BLE001
            continue
        field = png_map.to_working_grid(dec.index)
        # The percentile field, not the raw index: the only form that is
        # comparable from one byte-scaled frame to the next.
        v = np.sort(field[band][np.isfinite(field[band])])
        n = v.size
        if n == 0:
            continue
        pf = np.full(field.shape, np.nan)
        ok = np.isfinite(field)
        pf[ok] = 100.0 * np.searchsorted(v, field[ok], side="right") / n
        for run_key, lon_a, lat_a, lon_b, lat_b in _G["apers"].get(pos, ()):
            out.append({
                "run_key": run_key, "pos": int(pos),
                "y_a": apertures.aperture_stat(
                    pf, lon_a, lat_a, radius_deg=APERTURE_DEG,
                    min_cover=MIN_APERTURE_COVER),
                "y_b": apertures.aperture_stat(
                    pf, lon_b, lat_b, radius_deg=APERTURE_DEG,
                    min_cover=MIN_APERTURE_COVER),
                "mu_a": _mu_at(pos, lon_a, lat_a),
                "mu_b": _mu_at(pos, lon_b, lat_b),
            })
    return out


def _init_fits(cell_index: dict):
    PS._init(cell_index)
    _G["band"] = PS._G["band"]


def _fits_chunk(args):
    """One chunk of FITS frames -> their aperture rows, in BOTH units."""
    positions, apers_by_pos, fidx = args
    out = []
    band = _G["band"]
    for pos in positions:
        fi = fidx[pos]
        field = PS._G["contrast"].isel(time=fi).values.astype(float)
        mu = PS._G["mu"].isel(time=fi).values.astype(float)
        v = np.sort(field[band][np.isfinite(field[band])])
        n = v.size
        if n == 0:
            continue
        pf = np.full(field.shape, np.nan)
        ok = np.isfinite(field)
        pf[ok] = 100.0 * np.searchsorted(v, field[ok], side="right") / n
        for run_key, lon_a, lat_a, lon_b, lat_b in apers_by_pos.get(pos, ()):
            r = {"run_key": run_key, "pos": int(pos),
                 "mu_a": float(mu[PS._ij(lon_a, lat_a)]),
                 "mu_b": float(mu[PS._ij(lon_b, lat_b)])}
            for suf, f in (("", pf), ("_dn", field)):
                r[f"y_a{suf}"] = apertures.aperture_stat(
                    f, lon_a, lat_a, radius_deg=APERTURE_DEG,
                    min_cover=MIN_APERTURE_COVER)
                r[f"y_b{suf}"] = apertures.aperture_stat(
                    f, lon_b, lat_b, radius_deg=APERTURE_DEG,
                    min_cover=MIN_APERTURE_COVER)
            out.append(r)
    return out


# ------------------------------------------------------------------ tables
def png_epochs(t0: pd.Timestamp, cov: pd.DataFrame | None
               ) -> tuple[pd.DataFrame, dict, int]:
    """The 304 PNG epochs, on the FITS frame table's own time origin."""
    paths = sorted((png_dir() / "304").glob("m360_*.png"))
    rows = []
    for p in paths:
        m = png_map.parse_png_name(p.name)
        rows.append({"name": p.name, "path": p, "t_obs": m["t_obs"]})
    fr = pd.DataFrame(rows).sort_values("t_obs").reset_index(drop=True)
    fr["pos"] = np.arange(len(fr))
    fr["t_days"] = (pd.to_datetime(fr.t_obs, utc=True)
                    - t0).dt.total_seconds() / 86400.0
    n_ref = 0
    if cov is not None and len(cov):
        c = cov[cov.wavelength == 304].set_index("name").frac_no_coverage
        fr["frac_no_coverage"] = fr.name.map(c)
        bad = fr.frac_no_coverage.fillna(0.0) > MAX_NO_COVERAGE
        n_ref = int(bad.sum())
        fr = fr[~bad].reset_index(drop=True)
        fr["pos"] = np.arange(len(fr))
    return fr, dict(zip(fr.pos, fr.path)), n_ref


def decimate(fr: pd.DataFrame) -> pd.DataFrame:
    """png6 -> png12: the epoch nearest each 00 and 12 UT slot.

    The FITS cadence, imposed on the PNG product.  Decimating the SAME series
    rather than fetching a different one is what makes the comparison a
    cadence comparison: every other property -- compositor, palette, aperture,
    estimator -- is held fixed by construction.
    """
    t = pd.to_datetime(fr.t_obs, utc=True)
    hod = t.dt.hour + t.dt.minute / 60.0 + t.dt.second / 3600.0
    d = np.minimum.reduce([np.abs(hod - h) for h in DECIMATE_HOURS]
                          + [np.abs(hod - 24.0)])
    keep = fr[d <= DECIMATE_TOL_H].copy()
    keep["slot"] = (t[d <= DECIMATE_TOL_H].dt.round("12h"))
    keep["d"] = d[d <= DECIMATE_TOL_H]
    keep = (keep.sort_values("d").drop_duplicates("slot")
            .sort_values("t_days").reset_index(drop=True))
    return keep.drop(columns=["slot", "d"])


def apertures_by_pos(runs: pd.DataFrame, fr: pd.DataFrame) -> dict:
    """Which apertures each epoch of a frame table must measure."""
    tv, pv = fr.t_days.values, fr.pos.values
    out: dict[int, list] = {}
    for r in runs.itertuples():
        lo, hi = r.t_start - PS.PAD_DAYS, r.t_end + PS.PAD_DAYS
        for p in pv[(tv >= lo) & (tv <= hi)]:
            out.setdefault(int(p), []).append(
                (r.run_key, float(r.lon_a), float(r.lat_a),
                 float(r.lon_b), float(r.lat_b)))
    return out


# -------------------------------------------------------------------- gate
def run_gate(pa: pd.DataFrame, pf: pd.DataFrame, pfr: pd.DataFrame,
             ffr: pd.DataFrame) -> dict:
    """Does the PNG path reproduce the FITS answer, at the SAME cadence?

    Matched on (run_key, epoch) with |dt| <= 3 h, pooled over every aperture
    measurement rather than over per-run statistics: a per-run rho is built
    from ~9 epochs and its scatter would be the estimator's, not the two
    products'.  The same construction as Arm D's gate, on the same floors.
    """
    from scipy.stats import spearmanr

    pt = dict(zip(pfr.pos, pd.to_datetime(pfr.t_obs, utc=True)))
    ft = dict(zip(ffr.pos, pd.to_datetime(ffr.t_obs, utc=True)))
    a = pa.copy()
    a["t"] = a.pos.map(pt)
    b = pf.copy()
    b["t"] = b.pos.map(ft)
    rows = []
    for key, ga in a.groupby("run_key"):
        gb = b[b.run_key == key]
        if gb.empty:
            continue
        ga = ga.sort_values("t")
        gb = gb.sort_values("t")
        m = pd.merge_asof(ga, gb, on="t", direction="nearest",
                          tolerance=pd.Timedelta(hours=GATE_MAX_DT_H),
                          suffixes=("_png", "_fits"))
        m = m.dropna(subset=["y_a_fits", "y_b_fits", "y_a_png", "y_b_png"])
        if len(m):
            rows.append(m)
    if not rows:
        return {"n": 0, "undecided": True, "rho_a": np.nan, "rho_b": np.nan,
                "rho_pooled": np.nan, "order_agree": np.nan,
                "pass": False,
                "why": "no matched aperture-epochs between the two paths"}
    m = pd.concat(rows, ignore_index=True)
    pooled_png = np.concatenate([m.y_a_png.values, m.y_b_png.values])
    pooled_fit = np.concatenate([m.y_a_fits.values, m.y_b_fits.values])
    ok = np.isfinite(pooled_png) & np.isfinite(pooled_fit)
    n = int(ok.sum())
    rho = (float(spearmanr(pooled_png[ok], pooled_fit[ok]).statistic)
           if n >= 4 else np.nan)
    br = ((m.y_a_png > m.y_b_png) == (m.y_a_fits > m.y_b_fits))
    agree = float(br.mean()) if len(br) else np.nan
    out = {"n": n, "n_pairs": int(len(m)), "undecided": n < GATE_MIN_N,
           "rho_pooled": rho,
           "rho_a": float(spearmanr(m.y_a_png, m.y_a_fits,
                                    nan_policy="omit").statistic),
           "rho_b": float(spearmanr(m.y_b_png, m.y_b_fits,
                                    nan_policy="omit").statistic),
           "order_agree": agree}
    out["pass"] = bool(not out["undecided"]
                       and np.isfinite(rho) and rho >= GATE_MIN_RHO
                       and np.isfinite(agree) and agree >= GATE_MIN_ORDER_AGREE)
    out["why"] = ("" if out["pass"] else
                  (f"only {n} matched measurements, fewer than the "
                   f"{GATE_MIN_N} stated" if out["undecided"] else
                   f"rho {rho:.4f} (floor {GATE_MIN_RHO}), order "
                   f"{agree:.4f} (floor {GATE_MIN_ORDER_AGREE})"))
    return out


# ------------------------------------------------------------------ report
def _med(s) -> float:
    s = np.asarray(s, dtype=float)
    s = s[np.isfinite(s)]
    return float(np.median(s)) if s.size else float("nan")


def paired_table(b6: pd.DataFrame, b12: pd.DataFrame,
                 cols: tuple[str, ...]) -> pd.DataFrame:
    """png6 against png12, on the runs BOTH measured."""
    from scipy.stats import wilcoxon

    j = b6.merge(b12, on="run_key", suffixes=("_6", "_12"))
    rows = []
    for c in cols:
        x, y = j[f"{c}_6"].values, j[f"{c}_12"].values
        ok = np.isfinite(x) & np.isfinite(y)
        p = np.nan
        if ok.sum() >= 6 and np.any(x[ok] != y[ok]):
            try:
                p = float(wilcoxon(x[ok], y[ok]).pvalue)
            except ValueError:
                p = np.nan
        rows.append({"statistic": c, "n": int(ok.sum()),
                     "png12": _med(y), "png6": _med(x),
                     "median_delta": _med(x[ok] - y[ok]), "wilcoxon_p": p})
    return pd.DataFrame(rows)


def main() -> int:
    ap_ = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap_.add_argument("--runs", type=int, default=0,
                     help="cap the number of pair-runs (0 = all)")
    ap_.add_argument("--min-epochs", type=int, default=6,
                     help="a run needs this many present epochs to be read")
    ap_.add_argument("--workers", type=int, default=0)
    a = ap_.parse_args()
    t0w = time.time()
    resources.apply_thread_limits(1)

    sets = [dict(t, set_tag=tag_of(t)) for t in probe_sets()]
    product = [s for s in sets if s["arm"] == "product"][0]
    cell_index = {
        s["set_tag"]: (s["detector"],
                       PS.cells_for_cube(s["detector"]).index(
                           (float(s["rung"]), float(s["min_area_deg2"]))))
        for s in sets}

    sci = science_frames().reset_index(drop=True)
    t_origin = pd.to_datetime(sci.t_obs, utc=True).min()
    ffr = pd.DataFrame({
        "pos": np.arange(len(sci)), "frame_index": sci.frame_index.values,
        "t_obs": pd.to_datetime(sci.t_obs, utc=True),
        "t_days": (pd.to_datetime(sci.t_obs, utc=True)
                   - t_origin).dt.total_seconds() / 86400.0,
        "one_observer": sci.one_observer.values})
    bad = set(int(p) for p in ffr.pos[ffr.one_observer.astype(bool)])
    links = pd.read_parquet(links_path())
    _, _, runs, _ = PS.build_plan(links, sets, ffr, "b", bad)

    runs = runs[runs.set_tag == product["set_tag"]].reset_index(drop=True)
    # An EVEN sample of the duration distribution when capped, never the
    # longest: the longest runs carry the most epochs, and a shuffle z grows
    # with n, so `--runs 8` on the head would report a cadence effect that is
    # the cap's doing.
    runs = runs.sort_values("duration_days").reset_index(drop=True)
    if a.runs and a.runs < len(runs):
        runs = runs.iloc[::max(1, len(runs) // a.runs)].head(a.runs)
    runs = runs.reset_index(drop=True)

    cov_p = probe_dir() / "png_coverage.parquet"
    cov = pd.read_parquet(cov_p) if cov_p.exists() else None
    pfr6, paths, n_refused = png_epochs(t_origin, cov)
    pfr12 = decimate(pfr6)

    print(f"Arm B at 6 hours, on the PNG series -- {product['set_tag']}")
    print(f"  {len(runs)} pair-runs at the product set, "
          f"median span {runs.duration_days.median():.1f} d")
    print(f"  {len(pfr6)} PNG epochs at 304 "
          f"({n_refused} refused above {MAX_NO_COVERAGE:.0%} no-coverage), "
          f"{len(pfr12)} after decimation to 00/12 UT")
    print(f"  {len(ffr) - len(bad)} FITS science frames "
          f"({len(bad)} one-observer, refused: D14/D15)")
    print(f"  aperture {APERTURE_DEG} deg, >= {MIN_APERTURE_COVER:.0%} of its "
          f"own cells covered; series = within-frame percentile, "
          f"band |lat| <= {PS.SWEEP_LAT:g}")

    # ---- the observer states at every PNG epoch, once, in the parent
    print("\n  SPICE at every PNG epoch (the 06/18 UT frames have no cube "
          "slice)", flush=True)
    st = ephemeris.spice_states(pfr6.t_obs.tolist())
    by_t: dict = {}
    for r in st.itertuples():
        by_t.setdefault(r.t_obs, []).append(
            (float(r.carr_lon), float(r.carr_lat), float(r.r_au)))
    states = {int(p): by_t.get(t, [])
              for p, t in zip(pfr6.pos, pfr6.t_obs)}
    nobs = _med([len(v) for v in states.values()])
    print(f"    {len(st)} states, {nobs:.0f} observers per epoch")

    nw = resources.worker_count(a.workers or None)

    # ---- png6
    ab6 = apertures_by_pos(runs, pfr6)
    order = sorted(ab6)
    chunks = [list(c) for c in np.array_split(np.array(order),
                                              max(1, min(nw * 4, len(order))))]
    print(f"\n  png6: {len(order)} epochs to read, {nw} workers", flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=nw, initializer=_init_png,
                             initargs=(ab6, states, PS.SWEEP_LAT)) as ex:
        for i, r in enumerate(ex.map(_png_chunk,
                                     [(c, paths) for c in chunks if len(c)]),
                              start=1):
            rows.extend(r)
            if i % 10 == 0 or i == len(chunks):
                print(f"    {i}/{len(chunks)} chunks  "
                      f"{time.time() - t0w:7.1f}s", flush=True)
    pa6 = pd.DataFrame(rows)

    # ---- png12: the SAME rows, at the decimated epochs
    keep = set(int(p) for p in pfr12.pos)
    pa12 = pa6[pa6.pos.isin(keep)].copy()

    # ---- fits12, re-measured in the same units
    abf = apertures_by_pos(runs, ffr[~ffr.pos.isin(bad)])
    forder = sorted(abf)
    fchunks = [list(c) for c in np.array_split(
        np.array(forder), max(1, min(nw * 4, len(forder))))]
    fidx = dict(zip(ffr.pos, ffr.frame_index))
    print(f"  fits12: {len(forder)} frames to read", flush=True)
    frows = []
    with ProcessPoolExecutor(max_workers=nw, initializer=_init_fits,
                             initargs=(cell_index,)) as ex:
        for i, r in enumerate(ex.map(_fits_chunk,
                                     [(c, abf, fidx)
                                      for c in fchunks if len(c)]), start=1):
            frows.extend(r)
            if i % 10 == 0 or i == len(fchunks):
                print(f"    {i}/{len(fchunks)} chunks  "
                      f"{time.time() - t0w:7.1f}s", flush=True)
    paf = pd.DataFrame(frows)

    # ---- the gate, BEFORE any cadence number is quoted
    print("\nTHE GATE: the PNG path against the FITS path, SAME cadence, "
          "same units")
    g = run_gate(pa12, paf, pfr12, ffr)
    print(f"  {g['n']} matched aperture measurements over "
          f"{g.get('n_pairs', 0)} epochs, |dt| <= {GATE_MAX_DT_H:g} h")
    print(f"  Spearman, pooled aperture percentile  {g['rho_pooled']:.4f}"
          f"   (gate: >= {GATE_MIN_RHO})")
    print(f"  agree on which aperture is brighter   {g['order_agree']:.4f}"
          f"   (gate: >= {GATE_MIN_ORDER_AGREE})")
    verdict = ("UNDECIDED" if g["undecided"]
               else ("PASS" if g["pass"] else "FAIL"))
    print(f"  VERDICT: {verdict}" + (f"  -- {g['why']}" if g["why"] else ""))

    # ---- the three Arm B runs, same estimator
    out = {}
    for name, apd, fr in (("png6", pa6, pfr6), ("png12", pa12, pfr12)):
        out[name] = PS.arm_b(apd, runs, fr)
    paf_pct = paf.rename(columns={"y_a": "y_a", "y_b": "y_b"})
    out["fits12_pct"] = PS.arm_b(paf_pct, runs, ffr[~ffr.pos.isin(bad)])
    paf_dn = paf.drop(columns=["y_a", "y_b"]).rename(
        columns={"y_a_dn": "y_a", "y_b_dn": "y_b"})
    out["fits12_contrast"] = PS.arm_b(paf_dn, runs, ffr[~ffr.pos.isin(bad)])

    # The per-epoch series, saved.  A null that preserves autocorrelation
    # needs the SERIES, not the per-run statistic, and re-reading 4522 PNGs
    # to try a second null would make trying one expensive enough to skip.
    ser = []
    for name, apd, fr in (("png6", pa6, pfr6), ("png12", pa12, pfr12),
                          ("fits12_pct", paf_pct, ffr[~ffr.pos.isin(bad)]),
                          ("fits12_contrast", paf_dn,
                           ffr[~ffr.pos.isin(bad)])):
        s = apd[["run_key", "pos", "y_a", "y_b", "mu_a", "mu_b"]].copy()
        s["t_days"] = s.pos.map(dict(zip(fr.pos, fr.t_days)))
        s["sampling"] = name
        ser.append(s)
    pd.concat(ser, ignore_index=True).to_parquet(
        probe_dir() / "cadence_series.parquet", index=False)

    for k, v in out.items():
        v["sampling"] = k
    allb = pd.concat(out.values(), ignore_index=True)
    allb.to_parquet(probe_dir() / "pairs_cadence.parquet", index=False)

    def usable(d: pd.DataFrame) -> pd.DataFrame:
        return d[(d.n_epochs_present >= a.min_epochs)
                 & d.window_complete.astype(bool)]

    print(f"\nthe three samplings, on runs with >= {a.min_epochs} present "
          "epochs and a complete window")
    print(f"  {'sampling':<16} {'runs':>5} {'epochs':>7} {'mures_rho':>10}"
          f" {'shuffle_z':>10} {'|lag_peak|':>11} {'transient':>10}")
    for k in ("fits12_contrast", "fits12_pct", "png12", "png6"):
        u = usable(out[k])
        tr = _med(np.r_[u.transient_frac_a.values, u.transient_frac_b.values])
        print(f"  {k:<16} {len(u):>5} "
              f"{_med(u.n_epochs_present):>7.0f} "
              f"{_med(u.mures_rho):>10.4f} {_med(u.shuffle_z):>10.4f} "
              f"{_med(np.abs(u.lag_peak_days)):>11.3f} {tr:>10.3f}")

    if not g["pass"]:
        print("\n  The gate did not pass, so NO cadence number is quoted "
              "from it.  Arm D's rule, applied here: a path that cannot "
              "reproduce the calibrated answer is not read for a new one.")
    else:
        cols = ("mures_rho", "shuffle_z", "lag_peak_days", "lag_half_days",
                "transient_frac_a", "n_epochs_present")
        pt = paired_table(usable(out["png6"]), usable(out["png12"]), cols)
        print("\nDOES DOUBLING THE CADENCE REVEAL ASYNCHRONY?  "
              "png6 against png12, the SAME runs, the SAME product")
        print(f"  {'statistic':<18} {'n':>5} {'png12':>10} {'png6':>10}"
              f" {'delta':>10} {'wilcoxon p':>11}")
        for r in pt.itertuples():
            print(f"  {r.statistic:<18} {r.n:>5} {r.png12:>10.4f} "
                  f"{r.png6:>10.4f} {r.median_delta:>+10.4f} "
                  f"{r.wilcoxon_p:>11.3g}")
        pt.to_parquet(probe_dir() / "cadence_paired.parquet", index=False)

    provenance.write_manifest(
        probe_dir() / "probe_splitting_cadence.manifest.json",
        provenance.build_manifest(
            step="probe_splitting_cadence",
            inputs=[str(links_path())],
            outputs=[str(probe_dir() / "pairs_cadence.parquet")],
            params={"set_tag": product["set_tag"], "n_runs": int(len(runs)),
                    "gate": g, "min_aperture_cover": MIN_APERTURE_COVER,
                    "max_no_coverage": MAX_NO_COVERAGE,
                    "selects_nothing": True, "registers_nothing": True}))
    print(f"\ndone in {time.time() - t0w:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
