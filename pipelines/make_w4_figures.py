#!/usr/bin/env python
"""The W4 figure set, light and dark, into output/figures/w4/.

h01 a detected frame with every ladder cell  ·  h02 counts and area against
time with the quiet-Sun drift  ·  h03 the area distribution per cell  ·
h04 THE WRAP FIGURE  ·  h05 the three one-observer frames and their masked
wedges  ·  h08 KMAS recall against emission angle, beside the confounded
sub-Earth version.

h06 baseline vs the adaptive upgrade through one unchanged criterion  ·
h07 sigma_field against time, the drift a width-based threshold imports.
Both come from stage 5's products and are skipped if it has not run.

    python pipelines/make_w4_figures.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai import grid                                      # noqa: E402
from stereo_butterflai.config import load_config                        # noqa: E402
from stereo_butterflai.crosslink import benchmark as bm                 # noqa: E402
from stereo_butterflai.detect import baseline, qc                       # noqa: E402
from stereo_butterflai.io import store                                  # noqa: E402
from stereo_butterflai.photometry import condition                      # noqa: E402
from stereo_butterflai.runstate import read_ledger                      # noqa: E402
from stereo_butterflai.viz import w4 as viz                             # noqa: E402

from _w3_common import (cube_path, geometry_cube_path,  # noqa: E402
                        photometry_dir, science_frames)  # noqa: E402
from _w4_common import (all_cells, catalog_dir, condq_cube_path,        # noqa: E402
                        detect_dir, is_licensed, promoted_primary_cell,
                        work_hash_w4)
from condition_cube import observer_wide, states_of                     # noqa: E402

PRIMARY = (1.9, 15.0)


def pick_frame(cat: pd.DataFrame) -> int:
    """A representative frame: the median object count at the primary cell.

    Not the busiest frame.  Picking the most spectacular one would make the
    figure an advertisement rather than a description, and the median is
    reproducible from the catalogue by anyone.
    """
    n = cat[cat["primary"]].groupby("frame_index").size()
    return int((n - n.median()).abs().idxmin())


def wrap_strip(contrast: np.ndarray, half: float = 45.0) -> dict | None:
    """One real straddling object, labelled both ways.

    The comparison is the point: the SAME pixels, labelled with circular
    padding (what this project does) and with the constant padding
    Illarionov et al. 2020 chose.  Anything typed in by hand here would be
    an illustration of the claim rather than evidence for it.
    """
    lab_wrap, areas = baseline.detect(contrast, PRIMARY[0], PRIMARY[1],
                                      reference=None)
    if not len(areas):
        return None

    # Constant padding: label the array as-is, with no doubling at all.
    thr = baseline.threshold_level(contrast, PRIMARY[0], reference=None)
    binary = np.nan_to_num(contrast, nan=0.0) >= thr
    se = np.ones((3, 3), dtype=bool)
    binary = ndimage.binary_opening(ndimage.binary_closing(binary, se), se)
    lab_const = ndimage.label(binary)[0]

    # The straddling object with the most pixels on BOTH sides of the seam,
    # so the figure shows a genuine split rather than a sliver.
    best, best_score = None, 0
    for L in range(1, int(lab_wrap.max()) + 1):
        m = lab_wrap == L
        left = int(m[:, -40:].sum())
        right = int(m[:, :40].sum())
        if min(left, right) > best_score:
            best, best_score = L, min(left, right)
    if best is None or best_score < 5:
        return None

    cols = np.arange(grid.WORKING_NLON)
    keep = (cols < int(half / grid.WORKING_D)) | \
           (cols >= grid.WORKING_NLON - int(half / grid.WORKING_D))
    roll = np.roll(np.arange(grid.WORKING_NLON), int(half / grid.WORKING_D))
    sel = roll[np.roll(keep, int(half / grid.WORKING_D))]

    lat = grid.working_lat()
    m = lab_wrap == best
    rows = np.where(m.any(axis=1))[0]
    r0, r1 = max(rows[0] - 8, 0), min(rows[-1] + 9, len(lat))

    lon_rel = np.concatenate([np.arange(-half, 0, grid.WORKING_D),
                              np.arange(0, half, grid.WORKING_D)])
    joined = np.where(m, 1, 0)[r0:r1][:, sel]
    split = lab_const[r0:r1][:, sel]
    # Keep only the constant-padding labels that overlap the object, so the
    # count in the title is about this object and not the whole strip.
    keep_labs = set(np.unique(split[joined > 0])) - {0}
    split = np.where(np.isin(split, list(keep_labs)), split, 0)
    return {"lon": lon_rel[:split.shape[1]], "lat": lat[r0:r1],
            "joined": joined, "split": split}


def main() -> int:
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    # Default into docs/, as W2 and W3 do: a report that links to figures
    # the repo does not carry is a broken report, and writing them to
    # output/ by default is how the W3b link came to dangle.
    ap.add_argument("--out", type=Path,
                    default=ROOT / "docs" / "results" / "figures" / "w4")
    a = ap.parse_args()

    cfg = load_config()
    out_dir = a.out
    out_dir.mkdir(parents=True, exist_ok=True)

    cat_path = catalog_dir() / "detections_w4_parity.parquet"
    if not cat_path.exists():
        print("the catalogue is not built; run pipelines/build_catalogue.py")
        return 1
    cat = pd.read_parquet(cat_path)
    cube = store.open_cube(condq_cube_path("parity"))
    sci = science_frames()

    # ------------------------------------------------------------ h01, h04
    i = pick_frame(cat)
    contrast = cube.contrast.isel(time=i).values.astype("float64")
    labels = {}
    for r, f in all_cells():
        lab, _a = baseline.detect(contrast, float(r), float(f), reference=None)
        labels[(float(r), float(f))] = lab
    row = sci[sci.frame_index == i].iloc[0]
    frame = {"contrast": contrast, "labels": labels, "t_obs": row.t_obs,
             "level": baseline.threshold_level(contrast, PRIMARY[0],
                                               reference=None)}
    print(f"  h01/h04 frame {i} ({str(row.t_obs)[:16]}), "
          f"{int(labels[PRIMARY].max())} objects at the primary cell")

    strip = wrap_strip(contrast)
    if strip is None:
        # Not every frame has a straddling object; find one that does.
        for cand in cat.loc[cat["primary"] & cat["straddles_seam"],
                            "frame_index"].unique()[:12]:
            c2 = cube.contrast.isel(time=int(cand)).values.astype("float64")
            strip = wrap_strip(c2)
            if strip is not None:
                print(f"  h04 uses frame {int(cand)} for the strip")
                break

    # ------------------------------------------------------------ h02
    quiet = sci[["frame_index", "t_obs", "quiet_sun"]].copy()
    from stereo_butterflai.photometry.clv import carrington_rotation
    quiet["rotation"] = [int(carrington_rotation(t)) for t in quiet["t_obs"]]
    quiet = quiet.groupby("rotation", as_index=False)["quiet_sun"].median()

    # ------------------------------------------------------------ h05
    wedges = []
    raw = store.open_cube(cube_path())
    wide = observer_wide()
    led = read_ledger(detect_dir() / ".detect_parity_done.jsonl",
                      work_hash_w4())
    killed = {int(v["frame_index"]): int(v.get("wedge_finite_masked", 0))
              for v in led.values()}
    for _, r in sci[sci.one_observer].iterrows():
        j = int(r.frame_index)
        st = states_of(wide[wide.t_obs == r.t_obs].iloc[0])
        _mu, _w, info = condition.frame_geometry(
            st, raw.euv304.isel(time=j).values, one_observer=True,
            rule=cfg.preregistered.winner_rule)
        mask = qc.wedge_mask(st, missing=info["missing"],
                              cutoff_deg=info["cutoff_deg"])
        # How much of the wedge the COMPOSITOR filled with above-floor
        # values.  Measured on the raw frame, because the conditioned field
        # has already had the no-data question answered upstream (D16).
        rawf = raw.euv304.isel(time=j).values
        mm = np.broadcast_to(np.asarray(mask), rawf.shape)
        floor = float(cfg.preregistered.low_signal_floor)
        above = float(np.mean(np.nan_to_num(rawf[mm], nan=-1.0) >= floor))
        wedges.append({
            "contrast": cube.contrast.isel(time=j).values.astype("float64"),
            "mask": mask,
            "date": str(r.t_obs)[:10], "observer": info["missing"],
            "cutoff": float(info["cutoff_deg"]),
            "above_floor_pct": 100.0 * above,
            "n_finite": killed.get(j, 0)})
    print(f"  h05 {len(wedges)} one-observer frames")

    # ------------------------------------------------------------ h08
    summ_mu = summ_dist = None
    cells: list = []
    bench = catalog_dir() / "kmas_benchmark_parity.parquet"
    if bench.exists():
        b = pd.read_parquet(bench)
        pb = b[(b["rung"] == PRIMARY[0]) &
               (b["min_area_deg2"] == PRIMARY[1])].copy()
        summ_mu = bm.summarise(pb, by="mu_to_winner",
                               bins=np.array([0.0, 0.2, 0.4, 0.6, 0.8, 1.0]))
        # The confounded axis, computed from OUR ephemeris (hard rule 11) so
        # the comparison is like for like and the difference is the physics.
        pb["sub_earth_deg"] = np.abs(grid.lon_delta(
            pb["lon"].to_numpy(),
            np.array([grid.L0(t) for t in pb["t_obs"]])))
        summ_dist = bm.summarise(pb, by="sub_earth_deg",
                                 bins=np.array([0, 18, 36, 54, 72, 90]))
        for (r, f), g in b.groupby(["rung", "min_area_deg2"]):
            cells.append((float(r), float(f), int(len(g)),
                          float(g["recovered"].mean()), is_licensed(r, f)))
        cells.sort(key=lambda c: (c[0], c[1]))
        print(f"  h08 recall {pb['recovered'].mean():.4f} at the primary cell")

    # ------------------------------------------------------- h06, h07
    upgrade = None
    g_up_p = detect_dir() / "upgrade_gate.parquet"
    st_p = detect_dir() / "upgrade_frame_stats.parquet"
    if g_up_p.exists() and st_p.exists():
        gu = pd.read_parquet(g_up_p)
        # The PRE-REGISTERED policy only.  The clipped diagnostic is in the
        # table and in the report; putting it in the figure beside the
        # deciding one would invite reading it as a third verdict.
        gu = gu[(gu["variant"] == "conditioned_q")
                & (gu["policy"] == "plain")]
        gb = None
        base_p = photometry_dir() / "h1q_gate.parquet"
        if base_p.exists():
            b = pd.read_parquet(base_p)
            gb = b[(b["variant"] == "conditioned_q")
                   & (b.get("split", "all") == "all")].rename(
                       columns={"rung": "rung"})
        man = detect_dir() / "upgrade.manifest.json"
        promoted = False
        if man.exists():
            import json
            promoted = bool(json.loads(man.read_text())
                            .get("params", {}).get("promoted", False))
        upgrade = {"gate_up": gu, "gate_base": gb,
                   "gate_max_sigma": float(cfg.preregistered.gate_max_sigma),
                   "promoted": promoted,
                   "stats": pd.read_parquet(st_p)}
        print(f"  h06 upgrade gate: {int((gu.sigma_poisson <= cfg.preregistered.gate_max_sigma).sum())}"
              f" of {len(gu)} cells pass")
        print(f"  h07 sigma_field over {len(upgrade['stats'])} frames")
    else:
        print("  h06/h07 skipped: W4 stage 5 has not written its products")

    # ------------------------------------------------------------ h09
    # The promotion's two halves point opposite ways: h06 shows the gate
    # margin, h09 shows what it cost in completeness.  Neither is the whole
    # verdict, so the figure set carries both or neither.
    completeness = None
    bench_a = catalog_dir() / "kmas_benchmark_adaptive_parity.parquet"
    if bench_a.exists() and summ_mu is not None:
        ba = pd.read_parquet(bench_a)
        pa_cell = promoted_primary_cell()
        pa = ba[(ba["rung"] == float(pa_cell["rung"])) &
                (ba["min_area_deg2"] == float(pa_cell["min_area_deg2"]))]
        summ_a = bm.summarise(pa, by="mu_to_winner",
                              bins=np.array([0.0, 0.2, 0.4, 0.6, 0.8, 1.0]))
        cells_a = sorted((float(r), float(f), float(g["recovered"].mean()))
                         for (r, f), g in ba.groupby(["rung",
                                                      "min_area_deg2"]))
        cells_b = sorted((c[0], c[1], c[3]) for c in cells)
        completeness = {"summ_b": summ_mu, "summ_a": summ_a,
                        "cells_b": cells_b, "cells_a": cells_a}
        print(f"  h09 promoted recall {pa['recovered'].mean():.4f} against "
              f"the baseline's {summ_mu['recall'].mean():.4f}-ish primary")

    made = viz.all_figures(frame, quiet, cat, strip, wedges,
                           summ_mu, summ_dist, cells, out_dir, upgrade,
                           completeness)
    for p in made:
        print(f"  wrote {p}")
    print(f"{len(made)} files in {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
