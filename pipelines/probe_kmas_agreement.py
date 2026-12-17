#!/usr/bin/env python
"""Diagnostic: WHERE does EUV disagree with the sunspots, and is it fixable?

**Outside the hashed stage chain**, the same standing as
``probe_fragmentation.py`` and ``probe_splitting_signals.py``: it reads
products W4 and W6 already wrote, writes parquet into ``output/probe/``, is
keyed on nothing and read by nothing.  ``config/project.yaml`` is untouched,
so no W4, W5 or W6 product goes stale.

THE QUESTION, put by the PI on 2026-12-16: what would maximise agreement
between the sunspot record and the EUV catalogue?  Agreement fails in two
directions and only one of them is a defect, so they are measured apart:

* **Too coarse.**  One EUV object holds two or more sunspot groups --
  46.79% of recovered group-days at the product cell.  This is the target.
* **Missed.**  A near-side sunspot group with no EUV object at all --
  5.66% at the product cell, once D29's phantoms are out of the
  denominator.  Section 1 asks whether those are SMALL or FAINT, because
  the two have different fixes and only one of them is cheap.
* (A third, not measured here because it is not an error: EUV has 4.21
  objects per sunspot group.  304 A plage without a sunspot is real
  structure.  Forcing that ratio down means deleting emission.)

**IT SELECTS NOTHING, and that is the whole reason it can be run at all.**
KMAS is near-side only and the near side rotates in Carrington longitude at
exactly the Carrington rate -- hazard H1's period.  A cell, a rung or a
splitting threshold chosen to maximise agreement here would be chosen by an
observer-locked statistic, which is what hard rule 8 and PI decision D4
forbid, and it would put an m = 3 term into the object definition that
Headline B is trying to measure.  Every number below is an OUTCOME to be
reported after a rule is pre-registered on other grounds, never an input to
choosing one.  ``one_to_one`` in particular is an attractive nuisance: it
is a single number that looks exactly like an objective function, and it
must not be used as one.

**D29 IS LOAD-BEARING HERE.**  The benchmark tables were written before the
repair and still carry the 131 phantom group-days at Carrington (0, 0).
They are never recovered, so they would be a QUARTER of section 1's missed
set -- 131 of 533 -- and section 1 would have measured the sentinel.  They
are identified by the CONJUNCTION (lat == 0 AND lon == 0 AND area == 0),
the count is checked against the repaired table, and the conjunction's
uniqueness in the real data is printed rather than assumed.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from stereo_butterflai import grid                                # noqa: E402
from stereo_butterflai.io import store                            # noqa: E402
from stereo_butterflai.config import load_config                  # noqa: E402
from stereo_butterflai.detect import baseline                  # noqa: E402

from _w3_common import science_frames                          # noqa: E402
from _w4_common import (condq_cube_path, primary_for,          # noqa: E402
                        catalog_dir)
from _w6b_common import probe_dir                              # noqa: E402

BENCH = {"baseline": "kmas_benchmark_parity.parquet",
         "adaptive": "kmas_benchmark_adaptive_parity.parquet"}
REPAIRED = Path("data/crosslink/kmas_repaired_w6.parquet")


# ------------------------------------------------------------------ D29
def drop_phantoms(df: pd.DataFrame, *, verbose: bool = False) -> pd.DataFrame:
    """Remove D29's sentinel group-days, by the CONJUNCTION of their fields.

    Never by one field: `lat == 0` alone catches two real groups in this
    window and `lon == 0` alone catches two.  Only the conjunction is
    unique, which is the rule D29 set -- identify a no-data marker by the
    conjunction, show the conjunction is unique in the real data, and keep
    the rows with a flag rather than deleting at load.
    """
    sent = (df.lat == 0) & (df.lon == 0) & (df.area_corr == 0)
    if verbose:
        print(f"  D29   lat==0 alone {int((df.lat == 0).sum())}, "
              f"lon==0 alone {int((df.lon == 0).sum())}, "
              f"area==0 alone {int((df.area_corr == 0).sum())}, "
              f"CONJUNCTION {int(sent.sum())}")
    out = df.loc[~sent].copy()
    out.attrs["n_phantom"] = int(sent.sum())
    return out


def ladder(detector: str) -> pd.DataFrame:
    """One benchmark table, phantoms removed, one row per (group-day, cell)."""
    b = pd.read_parquet(catalog_dir() / BENCH[detector])
    b = drop_phantoms(b)
    b["detector"] = detector
    return b


# ----------------------------------------------------- section 1: the misses
def miss_covariates(prim: pd.DataFrame, lad: pd.DataFrame) -> pd.DataFrame:
    """Is a missed group-day recovered anywhere LOOSER on the same ladder?

    The decomposition that needs no cube: of the group-days the product
    cell misses, how many does loosening the AREA FLOOR alone recover, the
    RUNG alone, both, or neither.  `neither` is the set that no cell of the
    pre-registered ladder reaches -- the part that is not an operating-point
    choice at all.
    """
    key = ["frame_index", "group_id", "lon", "lat"]
    missed = prim.loc[~prim.recovered, key]
    out = missed.copy()
    for name, (r, f) in {"looser_floor": (1.9, 4.0),
                         "looser_rung": (1.6, 15.0),
                         "loosest": (1.6, 4.0)}.items():
        cell = lad[(lad.rung == r) & (lad.min_area_deg2 == f)]
        m = missed.merge(cell[key + ["recovered"]], on=key, how="left")
        out[name] = m.recovered.fillna(False).to_numpy()
    return out


def faint_or_small(prim: pd.DataFrame, rung: float, split: str,
                   verbose: bool = True) -> pd.DataFrame:
    """The cube read: does the missed group sit on a pixel ABOVE threshold?

    Above -- the pixel is bright enough and the object it belongs to failed
    the AREA floor, or the group sits just outside a detected footprint.
    That is a **small** miss, and the area floor is the lever.

    Below -- no threshold on this rung would ever have found it.  That is a
    **faint** miss, and no cell of the ladder reaches it.

    The level is measured on the field itself (``reference=None``), per D17:
    the conditioned band median is ~0.78, not 1.0, so a hard-coded reference
    would misplace every rung.  The contrast is a DIMENSIONLESS field, so the
    DN/s low-signal floor is never applied to it (D16) -- `conditioned_frame`
    already propagated the no-data mask as NaN upstream.
    """
    cube = store.open_cube(condq_cube_path(split))
    sci = science_frames()
    by_frame = dict(list(prim.groupby("frame_index")))
    rows, frames = [], sorted(by_frame)
    for n, fi in enumerate(frames):
        c = cube.contrast.isel(time=int(fi)).values.astype("float64")
        level = baseline.threshold_level(c, float(rung), reference=None)
        band = np.abs(grid.working_lat()) <= 60.0
        qs = np.nanmedian(c[band, :])
        g = by_frame[fi]
        i = grid.lat_index(g.lat.to_numpy(dtype=float))
        j = grid.lon_index(g.lon.to_numpy(dtype=float))
        val = c[i, j]
        rows.append(pd.DataFrame({
            "frame_index": fi, "group_id": g.group_id.to_numpy(),
            "lat": g.lat.to_numpy(), "lon": g.lon.to_numpy(),
            "area_corr": g.area_corr.to_numpy(),
            "mu_to_winner": g.mu_to_winner.to_numpy(),
            "recovered": g.recovered.to_numpy(),
            "contrast": val, "level": level, "quiet_sun": qs,
            "excess": val / level,
        }))
        if verbose and (n % 200 == 0 or n == len(frames) - 1):
            print(f"    frame {n + 1}/{len(frames)}", flush=True)
    out = pd.concat(rows, ignore_index=True)
    out["no_data"] = ~np.isfinite(out.contrast)
    out["above_threshold"] = out.contrast >= out.level
    return out


# -------------------------------------------------- section 2: the ladder
def agreement_table(lads: list[pd.DataFrame]) -> pd.DataFrame:
    """Recall and blending in ONE table, per cell, for both detectors.

    `one_to_one` = recall * (1 - blending): the fraction of near-side
    sunspot group-days that got an EUV object AND did not have to share it.
    It combines the two directions agreement fails in, and it is reported
    for every cell precisely so that no single cell can be presented as the
    answer.  **It is descriptive.  It is not an objective function.**
    """
    rows = []
    for lad in lads:
        det = lad.detector.iloc[0]
        for (r, f), g in lad.groupby(["rung", "min_area_deg2"]):
            rec = g[g.recovered]
            blend = float((rec.groups_in_object >= 2).mean())
            recall = float(g.recovered.mean())
            rows.append({
                "detector": det, "rung": float(r), "min_area_deg2": float(f),
                "licensed": bool(g.licensed.iloc[0]),
                "n_group_days": int(len(g)),
                "recall": recall,
                "blending": blend,
                "one_to_one": recall * (1.0 - blend),
                "mean_groups_in_object": float(rec.groups_in_object.mean()),
                "max_groups_in_object": int(rec.groups_in_object.max()),
                "median_object_deg2": float(rec.object_area_deg2.median()),
                "median_deg2_alone": float(
                    rec.loc[rec.groups_in_object == 1,
                            "object_area_deg2"].median()),
                "median_deg2_blended": float(
                    rec.loc[rec.groups_in_object >= 2,
                            "object_area_deg2"].median()),
            })
    return pd.DataFrame(rows).sort_values(
        ["detector", "rung", "min_area_deg2"]).reset_index(drop=True)


def main() -> int:
    load_config()   # validates; the probe reads no pre-registered constant
    split = "parity"
    prim_cell = primary_for("baseline")
    rung = float(prim_cell["rung"])
    floor = float(prim_cell["min_area_deg2"])

    print("DIAGNOSTIC: where EUV and the sunspot record disagree")
    print("  outside the hashed stage chain; keyed on nothing; "
          "config/project.yaml untouched")
    print("  IT SELECTS NOTHING -- KMAS is near-side only and the near side "
          "rotates at\n  hazard H1's period, so no cell may be CHOSEN by "
          "any number below (D4, rule 8)")
    print(f"  product cell {rung} x / {floor} deg2, split {split}")

    print("\n" + "=" * 72)
    print("0.  the denominator, and D29")
    print("=" * 72)
    raw = pd.read_parquet(catalog_dir() / BENCH["baseline"])
    p_raw = raw[(raw.rung == rung) & (raw.min_area_deg2 == floor)]
    drop_phantoms(p_raw, verbose=True)
    rep = pd.read_parquet(REPAIRED)
    n_marker = int(rep.is_no_group_marker.sum())
    base = ladder("baseline")
    adap = ladder("adaptive")
    prim = base[(base.rung == rung) & (base.min_area_deg2 == floor)].copy()
    n_phantom = len(p_raw) - len(prim)
    print(f"  repaired table says {n_marker} markers; this table drops "
          f"{n_phantom} -- {'AGREE' if n_marker == n_phantom else 'DISAGREE'}")
    assert n_marker == n_phantom, "the conjunction does not reproduce D29"
    print(f"  denominator  {len(p_raw)} -> {len(prim)} group-days")
    print(f"  recall       {p_raw.recovered.mean():.4f} -> "
          f"{prim.recovered.mean():.4f}  (W6 published 0.9265 -> 0.9434)")
    n_miss = int((~prim.recovered).sum())
    print(f"  missed       {n_miss} group-days ({1 - prim.recovered.mean():.4f}"
          f") over {prim.loc[~prim.recovered].frame_index.nunique()} frames")

    print("\n" + "=" * 72)
    print("1a. the misses, against the rest of the pre-registered ladder")
    print("=" * 72)
    cov = miss_covariates(prim, base)
    n = len(cov)
    both = cov.looser_floor | cov.looser_rung | cov.loosest
    print(f"  of {n} missed group-days at {rung} x / {floor} deg2:")
    for name, lab in (("looser_floor", f"{rung} x /  4 deg2 (AREA alone)"),
                      ("looser_rung", f"1.6 x / {floor:.0f} deg2 (RUNG alone)"),
                      ("loosest", "1.6 x /  4 deg2 (both)")):
        k = int(cov[name].sum())
        print(f"    recovered at {lab:30s} {k:4d}  ({k / n:.1%})")
    print(f"    recovered at NO looser cell{'':19s} {n - int(both.sum()):4d}  "
          f"({1 - both.mean():.1%})  <- not an operating point at all")

    print("\n" + "=" * 72)
    print("1b. small or faint?  the conditioned field at the group pixel")
    print("=" * 72)
    px = faint_or_small(prim, rung, split)
    px.to_parquet(probe_dir() / "kmas_miss_pixels.parquet", index=False)
    miss = px[~px.recovered]
    got = px[px.recovered]
    nd = int(miss.no_data.sum())
    fin = miss[~miss.no_data]
    above = int(fin.above_threshold.sum())
    print(f"  missed group-days with data: {len(fin)}  "
          f"(+{nd} on no-data pixels, a coverage property)")
    print(f"    ABOVE the {rung} x level -- bright enough, lost to the AREA "
          f"floor or just\n    outside a footprint:            {above:4d}  "
          f"({above / len(fin):.1%})   SMALL")
    print(f"    BELOW it -- no rung would have found them: "
          f"{len(fin) - above:4d}  ({1 - above / len(fin):.1%})   FAINT")
    print(f"\n  excess over the rung (contrast / level), median:")
    print(f"    recovered {got.excess.median():.3f}   "
          f"missed {fin.excess.median():.3f}   "
          f"missed-and-above {fin.loc[fin.above_threshold, 'excess'].median():.3f}")
    print(f"  KMAS area (corrected, MSH-like), median:")
    print(f"    recovered {got.area_corr.median():.1f}   "
          f"missed {fin.area_corr.median():.1f}   "
          f"missed-and-FAINT "
          f"{fin.loc[~fin.above_threshold, 'area_corr'].median():.1f}")
    print(f"    missed-and-SMALL "
          f"{fin.loc[fin.above_threshold, 'area_corr'].median():.1f}")
    print(f"  mu to the winning observer, median:")
    print(f"    recovered {got.mu_to_winner.median():.3f}   "
          f"missed {fin.mu_to_winner.median():.3f}   "
          f"-- the missed sit CLOSER to disc centre, so this is not a limb "
          f"effect")

    print("\n" + "=" * 72)
    print("1c. the two cuts together: is 0.9434 near a CEILING?")
    print("=" * 72)
    # The question 1a and 1b each answer half of.  A group-day that no
    # looser cell reaches AND that sits below the rung at its own pixel is
    # not an operating-point choice: no cell of the pre-registered ladder
    # was ever going to find it.  That set, and only that set, bounds what
    # loosening can buy.
    key = ["frame_index", "group_id"]
    j = fin.merge(cov.assign(any_looser=(cov.looser_floor | cov.looser_rung
                                         | cov.loosest))[key + ["any_looser"]],
                  on=key, how="left")
    j["any_looser"] = j.any_looser.fillna(False)
    ct = pd.crosstab(j.above_threshold, j.any_looser)
    ct.index = ["below rung (FAINT)", "above rung (SMALL)"]
    ct.columns = ["no looser cell", "some looser cell"]
    print(ct.to_string())
    hard = int(((~j.above_threshold) & (~j.any_looser)).sum())
    print(f"\n  UNREACHABLE by the whole ladder: {hard} of {len(j)} missed "
          f"({hard / len(j):.1%}),\n  which is {hard / len(prim):.2%} of all "
          f"{len(prim)} near-side group-days.")
    print(f"  So loosening could buy at most "
          f"{1 - hard / len(prim):.4f} recall, against {rung} x / "
          f"{floor:.0f}'s {prim.recovered.mean():.4f}:\n  a ceiling "
          f"{1 - hard / len(prim) - prim.recovered.mean():+.4f} away, and "
          f"every step toward it costs blending (section 2).")
    j.to_parquet(probe_dir() / "kmas_miss_classified.parquet", index=False)

    print("\n" + "=" * 72)
    print("2.  recall AND blending across both ladders")
    print("=" * 72)
    tab = agreement_table([base, adap])
    tab.to_parquet(probe_dir() / "kmas_agreement_ladder.parquet", index=False)
    print(f"{'det':9s} {'cell':12s} {'lic':4s} {'recall':>7s} {'blend':>7s} "
          f"{'1:1':>7s} {'mean g':>7s} {'deg2 1':>7s} {'deg2 2+':>8s}")
    for r in tab.itertuples(index=False):
        print(f"{r.detector:9s} {r.rung:.1f}x /{r.min_area_deg2:5.1f} "
              f"{'yes' if r.licensed else 'NO ':4s} {r.recall:7.4f} "
              f"{r.blending:7.4f} {r.one_to_one:7.4f} "
              f"{r.mean_groups_in_object:7.3f} {r.median_deg2_alone:7.1f} "
              f"{r.median_deg2_blended:8.1f}")
    # Three cross-checks against numbers this probe did not write.  Each
    # comes from a DIFFERENT path: W4 re-detects from the cube, W6 reads
    # stored label maps through the track sets, and this reads the stored
    # benchmark shards.  Agreement is evidence the shards are the detector.
    print("\n  cross-checks against things this probe did not write:")
    for det, r_, f_, name, want in (
            ("baseline", 1.9, 15.0, "blending", 0.4674),
            ("baseline", 1.9, 15.0, "recall", 0.9434),
            ("adaptive", 3.0, 15.0, "recall", 0.5390)):
        row = tab[(tab.detector == det) & (tab.rung == r_)
                  & (tab.min_area_deg2 == f_)].iloc[0]
        got_v = float(row[name])
        ok = abs(got_v - want) < 5e-4
        print(f"    {det:9s} {r_}x/{f_:.0f} {name:9s} {got_v:.4f} against "
              f"published {want:.4f}  [{'ok' if ok else 'DIFFERS'}]")

    best = tab.loc[tab.one_to_one.idxmax()]
    print(f"\n  highest one_to_one: {best.detector} "
          f"{best.rung:.1f}x / {best.min_area_deg2:.0f} deg2 at "
          f"{best.one_to_one:.4f}")
    print("  THIS IS NOT A RECOMMENDATION.  It is a near-side, "
          "observer-locked quantity;\n  choosing a cell by it is exactly "
          "what D4 forbids.  Reported so that the\n  number exists before a "
          "rule is pre-registered, never so it can pick one.")
    print(f"\n-> {probe_dir() / 'kmas_agreement_ladder.parquet'}")
    print(f"-> {probe_dir() / 'kmas_miss_pixels.parquet'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
