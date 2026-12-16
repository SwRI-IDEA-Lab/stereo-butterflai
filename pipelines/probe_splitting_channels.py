#!/usr/bin/env python
"""Diagnostic: does a hotter channel separate what 304 blends?  Arm D.

**Outside the hashed stage chain**, like the rest of the splitting probe, and
it **selects nothing** (hard rule 8, PI decision D4): a channel that
separates better here is a measurement, never a licence to detect in that
channel.  Any such rule would need a pre-registration of its own first, with
blending reported afterwards as an outcome.  It runs on whatever
the PNG mirror currently holds and **states its coverage** in every table it
writes, so a partial mirror produces a smaller answer and never a quieter
one.

THE SEQUENCE IS 0.08, 1.4, 1.8 MK -- THREE CHANNELS, NOT FOUR.  The
synchronic product at ``EUV_synchronic/euvi_aia/`` serves 195, 284 and 304;
``euvi_aia/171/`` is a 404 and the index lists no 171.  The 1.0 MK rung
between the chromosphere and the corona does not exist in this product, so
the sequence has two coronal points and the trend is read across two, not
three.  An earlier reading of the product page said otherwise; it was wrong,
and the decision to add 171 rested on it.

ONLY RANK STATISTICS CROSS.  The PNG is 8-bit and byte-scaled per frame.
That preserves the ORDER of intensities and nothing about their spacing, so
a saddle's existence, its location, which maximum is higher, and a depth
expressed as a within-frame PERCENTILE all transfer -- and a persistence in
field units does not.  **No physical depth is quoted for 195 or 284, under
any framing.**  ``io/png_map.py`` and ``detect/topology.percentile_of`` say
the same thing from their own ends.

THE GATE COMES FIRST, AND IT CAN FAIL.  304 is the only channel with both a
PNG and a FITS.  Stage 1 runs Arm A's statistics down both paths on the same
blended pairs and compares them.  That tests two things at once: whether the
palette inversion recovers the intensity order, and whether the 6-hourly
synchronic composite and the 12-hourly one agree at all -- they are
**different products**, and nothing guarantees they do.  **If 304 does not
reproduce, no 195 or 284 number is quoted.**  The gate's own threshold is
pre-stated below and is not adjusted after seeing it.

    python pipelines/probe_splitting_channels.py            # gate + channels
    python pipelines/probe_splitting_channels.py --gate-only
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai import grid, resources                          # noqa: E402
from stereo_butterflai.detect import topology                          # noqa: E402
from stereo_butterflai.io import png_map, store                        # noqa: E402
from stereo_butterflai.provenance import (build_manifest,              # noqa: E402
                                          write_manifest)

from _w3_common import science_frames                                  # noqa: E402
from _w4_common import condq_cube_path                                 # noqa: E402
from _w5_common import cells_for_cube, label_cube_path                 # noqa: E402
from _w6b_common import (APERTURE_DEG, channels_path, pairs_path,      # noqa: E402
                         png_channel_mk, png_channels, png_dir,
                         png_gate_path, probe_dir, probe_sets, tag_of)

#: How close a PNG epoch must be to a FITS frame to be called the same view.
#: Half the 6-hour PNG cadence: any looser and a "disagreement" could just be
#: three hours of solar rotation, which is 1.6 deg and more than a pixel.
GATE_MAX_DT_H = 3.0

#: THE GATE, STATED BEFORE IT IS RUN.  Over the paired 304 PNG/FITS
#: measurements of the same blended pairs:
#:   * the Spearman correlation of ``bottleneck_pct`` must be at least this,
#:     and
#:   * the two paths must agree on WHICH of the two cores is brighter at
#:     least this often.
#: Rank statistics both, because that is all a byte-scaled product can carry.
GATE_MIN_RHO = 0.60
GATE_MIN_ORDER_AGREE = 0.80

#: The stratified sample: how many blended pair-epochs to carry through the
#: channels, drawn EVENLY across the 304 saddle-depth range.  Evenly across
#: the range, never from one end -- picking the deepest saddles would make
#: Arm D a test of the cases Arm A has already answered.
N_STRATIFIED = 600


def png_table() -> pd.DataFrame:
    """What the mirror actually holds, right now."""
    rows = []
    for w in png_channels:
        d = png_dir() / str(w)
        if not d.is_dir():
            continue
        for p in sorted(d.glob("m360_*.png")):
            try:
                meta = png_map.parse_png_name(p.name)
            except ValueError:
                continue
            rows.append({"path": str(p), "name": p.name,
                         "wavelength": int(w), "t_obs": meta["t_obs"]})
    if not rows:
        raise RuntimeError("the PNG mirror is empty -- run "
                           "pipelines/harvest_pngs.py --phase 1 first")
    return pd.DataFrame(rows).sort_values(["wavelength", "t_obs"])


def _nearest(t: pd.Series, targets: pd.Series) -> tuple[np.ndarray, np.ndarray]:
    tv = t.values.astype("datetime64[ns]").astype("int64")
    gv = targets.values.astype("datetime64[ns]").astype("int64")
    o = np.argsort(gv)
    gs = gv[o]
    i = np.clip(np.searchsorted(gs, tv), 1, len(gs) - 1)
    pick = np.where(np.abs(gs[i - 1] - tv) <= np.abs(gs[i] - tv), i - 1, i)
    return o[pick], np.abs(gs[pick] - tv) / 3.6e12


def _pair_stats(field: np.ndarray, mask: np.ndarray, band: np.ndarray,
                a: tuple[float, float], b: tuple[float, float]) -> dict:
    """Arm A, in the only units that cross a byte-scaled product.

    Everything here is a rank: the bottleneck's percentile within the frame,
    the two cores' percentiles, and their difference.  No value is in field
    units and none may be added later without this docstring changing.
    """
    ij = [(int(grid.lat_index(lat)), int(grid.lon_index(lon)))
          for lon, lat in (a, b)]
    res = topology.analyse(field, mask, ij)
    bot = res.bottleneck.get((0, 1), np.nan)
    v = np.sort(field[band][np.isfinite(field[band])])

    def pct(x):
        if v.size == 0 or not np.isfinite(x):
            return float("nan")
        return float(100.0 * np.searchsorted(v, x, side="right") / v.size)

    cores = []
    for lon, lat in (a, b):
        from stereo_butterflai.detect import apertures
        m = apertures.aperture_mask(lon, lat, 2 * APERTURE_DEG) \
            & np.isfinite(field)
        cores.append(float(np.max(field[m])) if m.any() else np.nan)
    return {"bottleneck": bot, "bottleneck_pct": pct(bot),
            "core_a": cores[0], "core_b": cores[1],
            "core_a_pct": pct(cores[0]), "core_b_pct": pct(cores[1]),
            "depth_pct": min(pct(cores[0]), pct(cores[1])) - pct(bot),
            "a_brighter": (bool(cores[0] > cores[1])
                           if np.isfinite(cores[0]) and np.isfinite(cores[1])
                           else None)}


def run_gate(sp: pd.DataFrame, png: pd.DataFrame, sci: pd.DataFrame,
             max_rows: int = 400) -> pd.DataFrame:
    """304 PNG against 304 FITS, on the same blended pairs."""
    p304 = png[png.wavelength == 304].reset_index(drop=True)
    if p304.empty:
        return pd.DataFrame()
    idx, dt_h = _nearest(p304.t_obs, sci.t_obs)
    p304 = p304.assign(pos=idx, dt_hours=dt_h)
    p304 = p304[p304.dt_hours <= GATE_MAX_DT_H]
    have = set(p304.pos)
    g = sp[sp.pos.isin(have)].copy()
    if g.empty:
        return pd.DataFrame()
    if len(g) > max_rows:
        g = g.iloc[np.linspace(0, len(g) - 1, max_rows).round().astype(int)]
    by_pos = {int(r.pos): r for r in p304.itertuples()}

    cube = store.open_cube(condq_cube_path("parity")).contrast
    labs = {}
    for s in probe_sets():
        det = s["detector"]
        ci = cells_for_cube(det).index((float(s["rung"]),
                                        float(s["min_area_deg2"])))
        labs[tag_of(s)] = (store.open_cube(
            label_cube_path(det, "parity")).labels, ci)

    band = np.broadcast_to(
        (np.abs(grid.working_lat()) <= 70.0)[:, None],
        (grid.WORKING_NLAT, grid.WORKING_NLON)).copy()

    rows, cache = [], {}
    for r in g.itertuples():
        pm_row = by_pos[int(r.pos)]
        key = int(r.pos)
        if key not in cache:
            arr, ci = labs[r.set_tag]
            cache[key] = (
                cube.isel(time=int(r.frame_index)).values.astype(float),
                png_map.to_working_grid(png_map.decode(pm_row.path).index),
                arr.isel(time=int(r.pos), cell=ci).values)
        fits_f, png_f, lab = cache[key]
        foot = lab == int(r.label)
        if not foot.any():
            continue                                  # D27: empty label
        a = (r.core_a_lon, r.core_a_lat)
        b = (r.core_b_lon, r.core_b_lat)
        if not all(np.isfinite(x) for x in a + b):
            continue
        fs = _pair_stats(fits_f, band, band, a, b)
        ps = _pair_stats(png_f, band & np.isfinite(png_f), band, a, b)
        rows.append({"set_tag": r.set_tag, "pos": int(r.pos),
                     "label": int(r.label), "uid_a": r.uid_a,
                     "uid_b": r.uid_b, "png_name": pm_row.name,
                     "dt_hours": float(pm_row.dt_hours),
                     **{f"fits_{k}": v for k, v in fs.items()},
                     **{f"png_{k}": v for k, v in ps.items()}})
        if len(cache) > 24:
            cache.clear()
    return pd.DataFrame(rows)


def gate_verdict(g: pd.DataFrame) -> dict:
    from scipy.stats import spearmanr

    ok = g.dropna(subset=["fits_bottleneck_pct", "png_bottleneck_pct"])
    if len(ok) < 30:
        # NOT a failure of the PNG path: a failure to have enough of it yet.
        # The two read differently and must print differently, or a mirror
        # still loading looks like a decode that does not work.
        return {"n": int(len(ok)), "rho": np.nan, "rho_depth": np.nan,
                "order_agree": np.nan, "n_order": 0, "passes": False,
                "undecided": True, "min_rho": GATE_MIN_RHO,
                "min_order_agree": GATE_MIN_ORDER_AGREE,
                "why": f"only {len(ok)} paired measurements, fewer than the "
                       "30 this gate needs -- the mirror is still loading"}
    rho = float(spearmanr(ok.fits_bottleneck_pct,
                          ok.png_bottleneck_pct).statistic)
    o = ok.dropna(subset=["fits_a_brighter", "png_a_brighter"])
    agree = (float(np.mean(o.fits_a_brighter.astype(bool)
                           == o.png_a_brighter.astype(bool)))
             if len(o) else np.nan)
    dep = float(spearmanr(ok.fits_depth_pct, ok.png_depth_pct).statistic)
    passes = bool(rho >= GATE_MIN_RHO
                  and np.isfinite(agree) and agree >= GATE_MIN_ORDER_AGREE)
    return {"n": int(len(ok)), "rho": rho, "rho_depth": dep,
            "order_agree": agree, "n_order": int(len(o)), "passes": passes,
            "undecided": False,
            "min_rho": GATE_MIN_RHO,
            "min_order_agree": GATE_MIN_ORDER_AGREE,
            "why": "" if passes else
                   "the PNG path does not reproduce the FITS answer at 304"}


def run_channels(sp: pd.DataFrame, png: pd.DataFrame,
                 sci: pd.DataFrame) -> pd.DataFrame:
    """Arm A's rank statistics per channel, on a stratified sample."""
    d = sp.dropna(subset=["depth_aperture_pct", "core_a_lon",
                          "core_b_lon"]).sort_values("depth_aperture_pct")
    if d.empty:
        return pd.DataFrame()
    take = np.unique(np.linspace(0, len(d) - 1,
                                 min(N_STRATIFIED, len(d)))
                     .round().astype(int))
    d = d.iloc[take]

    band = np.broadcast_to(
        (np.abs(grid.working_lat()) <= 70.0)[:, None],
        (grid.WORKING_NLAT, grid.WORKING_NLON)).copy()
    t_of = dict(zip(np.arange(len(sci)), sci.t_obs))
    rows = []
    for w in png_channels:
        p = png[png.wavelength == w].reset_index(drop=True)
        if p.empty:
            continue
        idx, dt_h = _nearest(p.t_obs, sci.t_obs)
        p = p.assign(pos=idx, dt_hours=dt_h)
        p = p[p.dt_hours <= GATE_MAX_DT_H].drop_duplicates("pos")
        by_pos = {int(r.pos): r for r in p.itertuples()}
        cache: dict[int, np.ndarray] = {}
        for r in d.itertuples():
            pr = by_pos.get(int(r.pos))
            if pr is None:
                continue
            if int(r.pos) not in cache:
                if len(cache) > 24:
                    cache.clear()
                cache[int(r.pos)] = png_map.to_working_grid(
                    png_map.decode(pr.path).index)
            f = cache[int(r.pos)]
            m = band & np.isfinite(f)
            st = _pair_stats(f, m, band, (r.core_a_lon, r.core_a_lat),
                             (r.core_b_lon, r.core_b_lat))
            rows.append({
                "wavelength": w, "temperature_mk": png_channel_mk[w],
                "set_tag": r.set_tag, "pos": int(r.pos),
                "label": int(r.label), "uid_a": r.uid_a, "uid_b": r.uid_b,
                "sep_deg": float(r.sep_deg), "t_obs": t_of[int(r.pos)],
                "dt_hours": float(pr.dt_hours),
                "fits304_depth_pct": float(r.depth_aperture_pct),
                "fits304_bottleneck_pct": float(r.bottleneck_pct),
                **{k: v for k, v in st.items()
                   if k in ("bottleneck_pct", "core_a_pct", "core_b_pct",
                            "depth_pct", "a_brighter")}})
    return pd.DataFrame(rows)


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gate-only", action="store_true")
    ap.add_argument("--gate-rows", type=int, default=400)
    a = ap.parse_args()
    t0 = time.time()
    resources.apply_thread_limits(2)

    sp = pd.read_parquet(pairs_path())
    sci = science_frames().reset_index(drop=True)
    png = png_table()

    cov = png.groupby("wavelength").agg(n=("name", "size"),
                                        t_min=("t_obs", "min"),
                                        t_max=("t_obs", "max"))
    span = (sci.t_obs.max() - sci.t_obs.min()).days
    print("PNG MIRROR COVERAGE AS IT STANDS -- every number below is "
          "conditioned on this")
    for w, r in cov.iterrows():
        epochs = int(r.n)
        print(f"  {w:>3} A ({png_channel_mk[w]:.2f} MK): {epochs:5d} files, "
              f"{r.t_min.date()} to {r.t_max.date()} "
              f"({100.0 * epochs / (4 * span):.1f}% of a 6-hourly grid over "
              f"the {span}-day window)")
    print("  NOTE: 171 A is NOT served by this product (euvi_aia/171/ is a "
          "404).\n        The sequence has two coronal points, not three.")

    print("\nTHE GATE: 304 PNG against 304 FITS, same pairs, "
          f"|dt| <= {GATE_MAX_DT_H:g} h", flush=True)
    g = run_gate(sp, png, sci, max_rows=a.gate_rows)
    if g.empty:
        print("  no paired measurements yet -- the mirror does not reach "
              "any blended frame.  NOTHING IS QUOTED.")
        return 0
    g.to_parquet(png_gate_path(), index=False)
    v = gate_verdict(g)
    # Written whatever the verdict and whatever --gate-only says.  A figure
    # that cannot find the verdict draws the scatter without it, and a
    # channel comparison shown without its gate is a measurement of a
    # palette.
    (probe_dir() / "png_fits_gate.json").write_text(
        json.dumps(v, indent=2, sort_keys=True, default=str) + "\n")
    print(f"  {v['n']} paired measurements over "
          f"{g.png_name.nunique()} PNG frames")
    if v["undecided"]:
        print(f"  UNDECIDED -- {v['why']}")
        print("\nArm D is NOT reported, and the gate has NOT failed: those "
              "are different\nstates and must not be confused.  Re-run when "
              "the mirror has more.")
        return 0
    print(f"  Spearman(bottleneck percentile)  {v['rho']:.4f}   "
          f"(gate: >= {GATE_MIN_RHO})")
    print(f"  Spearman(depth percentile)       {v['rho_depth']:.4f}   "
          "(reported, not gated)")
    print(f"  agree on which core is brighter  {v['order_agree']:.4f}   "
          f"over {v['n_order']} pairs (gate: >= {GATE_MIN_ORDER_AGREE})")
    print(f"  VERDICT: {'PASS' if v['passes'] else 'FAIL'}"
          + (f" -- {v['why']}" if not v["passes"] else ""))

    if not v["passes"]:
        print("\nArm D IS NOT REPORTED.  The 304 path did not reproduce, so "
              "a 195 or 284\nnumber would be a measurement of the decode, "
              "not of the Sun.")
        return 0
    if a.gate_only:
        return 0

    print("\nthe temperature sequence, on a sample stratified by the 304 "
          f"saddle depth (n <= {N_STRATIFIED})", flush=True)
    ch = run_channels(sp, png, sci)
    if ch.empty:
        print("  no channel rows yet -- the mirror does not reach the "
              "stratified sample.")
        return 0
    ch.to_parquet(channels_path(), index=False)
    print(f"  {len(ch)} rows over {ch.wavelength.nunique()} channels")
    print(f"  {'channel':>8}  {'T (MK)':>7}  {'n':>5}  "
          f"{'depth pct':>10}  {'bottleneck pct':>15}")
    for w, gg in ch.groupby("wavelength"):
        print(f"  {w:>8}  {png_channel_mk[w]:>7.2f}  {len(gg):>5}  "
              f"{np.nanmedian(gg.depth_pct):>10.3f}  "
              f"{np.nanmedian(gg.bottleneck_pct):>15.3f}")
    print("  Depth is a WITHIN-FRAME PERCENTILE in every row.  A byte-scaled "
          "8-bit\n  product carries no physical depth, and none is quoted "
          "here for any channel.")

    write_manifest(probe_dir() / "probe_splitting_channels.manifest.json",
                   build_manifest(
                       step="W6b-probe",
                       inputs=[pairs_path()],
                       outputs=[png_gate_path(), channels_path()],
                       params={"note": "DIAGNOSTIC, outside the hashed stage "
                                       "chain.  Selects nothing.",
                               "gate": v, "channels": list(png_channels),
                               "n_gate_rows": int(len(g)),
                               "n_channel_rows": int(len(ch)),
                               "png_coverage": {int(w): int(r.n)
                                                for w, r in cov.iterrows()},
                               "gate_max_dt_h": GATE_MAX_DT_H,
                               "n_stratified": N_STRATIFIED}))
    print(f"\ndone in {time.time() - t0:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
