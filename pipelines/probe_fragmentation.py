#!/usr/bin/env python
"""Diagnostic: which changes to the baseline would FRAGMENT blended regions?

**Outside the hashed stage chain, and deliberately so** -- the same standing
as ``measure_clv_by_brightness.py``.  It reads the conditioned cube and the
KMAS reference, writes one parquet into ``output/``, and is keyed on nothing:
it must be possible to add a method here without declaring a single detection
shard stale.  Nothing in W4 reads its output.

THE QUESTION.  Nearly half the sunspot groups W4 recovers share their EUV
object with another group (**blending**).  An extended 304 A plage envelope
can hold two or three sunspot groups, and W5 will have to decide whether that
envelope is one object with a complicated interior or several objects that
happen to touch.  This script measures what each candidate change would cost
and buy, so that decision is made against numbers rather than intuition.

THREE THINGS IT IS NOT.

* **It is not a tuning run, and its output may not select a rule.**  KMAS is
  near-side only, and the near side rotates in Carrington longitude at exactly
  the Carrington rate -- hazard H1's period.  Choosing a splitting parameter
  by minimising blending would let a near-side, observer-locked statistic
  define the detector, which is precisely what hard rule 8 and PI decision D4
  forbid.  Any rule adopted from this must be pre-registered on its own
  grounds FIRST, with blending reported afterwards as an outcome.
* **It is not a bug report.**  Blending may be correct.  EUV 304 A plage is
  genuinely more extended than the sunspot groups inside it, and W4's 4.21 : 1
  EUV-to-sunspot excess sits inside the published 2-5x.  Splitting to match
  KMAS would make the EUV catalogue imitate a sunspot catalogue: a scientific
  choice, not a correction.
* **It is not free.**  Every method here changes the detection RULE, so the
  W3b gate would no longer transfer verbatim (PI decision D1, `verify_w4.py`
  check 7) and would have to be re-run -- which is what stage 5's machinery
  now makes cheap.

WHY ``area_kept`` IS IN THE TABLE.  Blending alone cannot tell a split from a
deletion: a method that shatters a footprint into sub-floor crumbs deletes
them at the area filter and reports blending near zero while destroying the
science.  The h-maxima rows do exactly that, and only the conserved-area
column shows it.  Read the two together or not at all.

    python pipelines/probe_fragmentation.py            # 60 frames
    python pipelines/probe_fragmentation.py --frames 200
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai import grid, resources                            # noqa: E402
from stereo_butterflai.crosslink import benchmark as bm                  # noqa: E402
from stereo_butterflai.crosslink import kmas_reference as kr             # noqa: E402
from stereo_butterflai.detect import baseline                            # noqa: E402
from stereo_butterflai.io import store                                   # noqa: E402

from _w3_common import science_frames                                    # noqa: E402
from _w4_common import (condq_cube_path, detect_dir,                     # noqa: E402
                        kmas_csv_path, primary_cell)

_W = None


def _weights() -> np.ndarray:
    global _W
    if _W is None:
        _W = grid.cell_area_deg2(grid.working_lat())[:, None]
    return _W


def _filter_by_area(labels: np.ndarray, min_area: float):
    """The baseline's own cos(lat)-weighted area floor, applied to a label map."""
    w = _weights()
    keep, areas = [], {}
    for lab in range(1, int(labels.max()) + 1):
        a = float(np.sum(np.where(labels == lab, w, 0.0)))
        if a >= float(min_area):
            keep.append(lab)
            areas[lab] = a
    out = np.zeros_like(labels)
    for new, lab in enumerate(keep, start=1):
        out[labels == lab] = new
    return out, [areas[lab] for lab in keep]


def _footprint(field: np.ndarray, level: float, se: int = 3) -> np.ndarray:
    """The doubled, closed, opened mask -- the baseline's, unchanged (D12)."""
    s = np.ones((se, se))
    d = grid.double_longitude(field > level)
    return ndimage.binary_opening(ndimage.binary_closing(d, s), s)


def _split_by_markers(field: np.ndarray, foot: np.ndarray,
                      markers: np.ndarray, min_area: float):
    """Watershed the footprint at its saddles, keeping unmarked parts whole.

    A footprint containing no marker is NOT dropped: it is relabelled as one
    object, so the method can only ever split, never delete outright.  What it
    can still do is push a fragment below the area floor, which is what
    ``area_kept`` is in the summary to expose.
    """
    from skimage.segmentation import watershed
    ws = watershed(-np.nan_to_num(field, nan=0.0), markers=markers, mask=foot)
    orphan = foot & (ws == 0)
    if orphan.any():
        ol, _ = ndimage.label(orphan)
        ws = np.where(orphan, ol + int(ws.max()), ws)
    return _filter_by_area(grid.undouble_labels(ws, grid.WORKING_NLON),
                           min_area)


# ------------------------------------------------------------------ methods
def m_baseline(field, level, min_area, *, se=3):
    """What W4 does today."""
    return _filter_by_area(
        grid.undouble_labels(ndimage.label(_footprint(field, level, se))[0],
                             grid.WORKING_NLON), min_area)


def m_no_closing(field, level, min_area):
    """Drop the closing step: fewer bridges -- and fewer filled interiors."""
    d = ndimage.binary_opening(grid.double_longitude(field > level),
                               np.ones((3, 3)))
    return _filter_by_area(
        grid.undouble_labels(ndimage.label(d)[0], grid.WORKING_NLON), min_area)


def m_seeded(field, level, min_area, core_mult, rung):
    """Hysteresis: the footprint at ``level``, split by its cores above it.

    The extended region survives; a footprint holding two separate cores
    becomes two objects, divided at the intensity saddle between them.  The
    core level is the same relative construction as the footprint's, so this
    inherits hard rule 2 rather than introducing an absolute number.
    """
    foot = _footprint(field, level)
    core = ndimage.binary_opening(
        grid.double_longitude(field > level * (core_mult / rung)),
        np.ones((3, 3)))
    markers, n = ndimage.label(core)
    if n == 0:
        return m_baseline(field, level, min_area)
    return _split_by_markers(grid.double_longitude(field), foot, markers,
                             min_area)


def m_hmax(field, level, min_area, h):
    """Watershed on h-maxima: split at saddles deeper than ``h`` field units."""
    from skimage.morphology import h_maxima
    foot = _footprint(field, level)
    dfield = np.nan_to_num(grid.double_longitude(field), nan=0.0)
    markers, n = ndimage.label(h_maxima(np.where(foot, dfield, 0.0), h) > 0)
    if n == 0:
        return m_baseline(field, level, min_area)
    return _split_by_markers(grid.double_longitude(field), foot, markers,
                             min_area)


def methods(rung: float) -> dict:
    return {
        "baseline (closing+opening 3x3)": lambda f, l, a: m_baseline(f, l, a),
        "no closing": m_no_closing,
        "5x5 structuring element": lambda f, l, a: m_baseline(f, l, a, se=5),
        "seeded by 2.2x cores": lambda f, l, a: m_seeded(f, l, a, 2.2, rung),
        "seeded by 2.5x cores": lambda f, l, a: m_seeded(f, l, a, 2.5, rung),
        "seeded by 3.0x cores": lambda f, l, a: m_seeded(f, l, a, 3.0, rung),
        "h-maxima h=0.5": lambda f, l, a: m_hmax(f, l, a, 0.5),
        "h-maxima h=1.0": lambda f, l, a: m_hmax(f, l, a, 1.0),
        "h-maxima h=2.0": lambda f, l, a: m_hmax(f, l, a, 2.0),
    }


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--frames", type=int, default=60,
                    help="how many evenly spaced science frames to probe")
    a = ap.parse_args()

    resources.apply_thread_limits(2)
    prim = primary_cell()
    rung, floor = prim["rung"], prim["min_area_deg2"]

    sci = science_frames().reset_index(drop=True)
    km = kr.load(kmas_csv_path(), t_start=sci.t_obs.min(), t_end=sci.t_obs.max())
    assigned = bm.assign_to_frames(km, sci, window_h=12.0)
    cube = store.open_cube(condq_cube_path("parity"))
    fns = methods(rung)

    print(f"fragmentation probe at the primary cell {rung}x / {floor:.0f} deg2")
    print(f"  {resources.budget_line()}")
    print(f"  {a.frames} frames requested\n")

    pick = np.linspace(0, len(sci) - 1, a.frames).round().astype(int)
    rows = []
    for n, ri in enumerate(pick):
        r = sci.iloc[ri]
        # The three one-observer frames need frame_geometry to mask their
        # wedge; a probe that skipped the mask would detect objects in a
        # region nobody imaged (D14, D15).  Skipped, and counted.
        if bool(r.one_observer):
            continue
        g = assigned[assigned.frame_row == sci.index[ri]]
        if g.empty:
            continue
        c = cube.contrast.isel(time=int(r.frame_index)).values.astype("float64")
        level = baseline.threshold_level(c, rung, reference=None)
        cc = np.nan_to_num(c, nan=0.0, posinf=0.0, neginf=0.0)
        for name, fn in fns.items():
            lab, areas = fn(cc, level, floor)
            rec, which = bm.recover(lab, g.lon.to_numpy(), g.lat.to_numpy())
            cnt = (pd.Series(which[rec]).value_counts() if rec.any()
                   else pd.Series(dtype=int))
            gio = np.array([cnt.get(w, 0) for w in which])
            rows.append({
                "method": name, "frame_index": int(r.frame_index),
                "n_objects": len(areas), "n_groups": int(len(g)),
                "n_recovered": int(rec.sum()),
                "n_blended": int(((gio > 1) & rec).sum()),
                "total_area_deg2": float(np.sum(areas)) if areas else 0.0,
                "median_area_deg2": float(np.median(areas)) if areas else np.nan})
        if n % 20 == 0:
            print(f"  frame {int(r.frame_index)}  ({n + 1}/{len(pick)})",
                  flush=True)

    d = pd.DataFrame(rows)
    if d.empty:
        raise SystemExit("no frames probed")
    # Beside the detection products rather than among them: the filename
    # says probe, nothing in W4 reads it, and it carries no manifest because
    # it is not a product of record.
    out = detect_dir() / "fragmentation_probe.parquet"
    d.to_parquet(out)

    first = list(fns)[0]
    base_area = d[d.method == first].total_area_deg2.mean()
    nfr = d.frame_index.nunique()
    print(f"\n{nfr} frames, {int(d[d.method == first].n_groups.sum())} "
          f"group-days\n")
    print(f"{'method':32s} {'obj/frame':>9s} {'recall':>7s} {'blended':>8s} "
          f"{'area kept':>9s} {'med area':>9s}")
    base = None
    for name in fns:
        s = d[d.method == name]
        recall = s.n_recovered.sum() / s.n_groups.sum()
        blend = s.n_blended.sum() / max(1, s.n_recovered.sum())
        line = (f"{name:32s} {s.n_objects.mean():9.1f} {recall:7.4f} "
                f"{blend:8.4f} {s.total_area_deg2.mean() / base_area:9.3f} "
                f"{s.median_area_deg2.mean():9.1f}")
        if base is None:
            base = (s.n_objects.mean(), recall, blend)
        else:
            line += (f"   obj {s.n_objects.mean() / base[0]:4.2f}x  "
                     f"recall {recall - base[1]:+.4f}  "
                     f"blend {blend - base[2]:+.4f}")
        print(line)
    print("\n  blended  = fraction of RECOVERED groups sharing their EUV")
    print("             object with at least one other group")
    print("  area kept= total detected area / the baseline's, which is what")
    print("             separates a SPLIT from a DELETION.  A method with")
    print("             near-zero blending and low area kept has destroyed")
    print("             the footprint, not divided it.")
    print(f"\n  wrote {out}")
    print("  THIS SELECTS NOTHING (hard rule 8, decision D4): KMAS is "
          "near-side only\n  and the near side rotates at exactly the "
          "Carrington rate.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
