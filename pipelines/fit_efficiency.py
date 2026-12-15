#!/usr/bin/env python
"""W3 stage 2: fit the efficiency field epsilon(mu, lat) on the CLV stack.

Three things come out of this stage, and only the first is applied.

1. **The shared curve**, fitted on all three observers pooled.  This is what
   conditions the cube.  It is normalised so epsilon == 1 at mu == 1, which is
   what makes the pre-registered threshold ladder transfer verbatim.
2. **Per-observer curves**, fitted separately and REPORTED, NEVER APPLIED.
   They are this product's inter-instrument transform -- the thing defect D5
   records the compositor as never having computed, since it "never normalises
   EUVI-A against EUVI-B at all".  They are not applied because a fitted
   per-observer multiplicative offset is itself an observer-locked m = 3 term,
   which is hazard H1's exact morphology; correcting with it would risk
   manufacturing or erasing the very thing the W3 gate tests.
3. **Per-rotation curves**, to answer a question nothing in the literature
   does: hazard H2 says the quiet-Sun LEVEL drifts 401 -> 346 DN/s across the
   window, but whether the centre-to-limb SHAPE drifts with it is unmeasured.
   Either answer is a W3 finding.

The stage is short and idempotent, so its resume unit is the whole stage; the
output is written atomically (temp file, fsync, rename) so a kill cannot leave
a product that reads as a valid but wrong table.

    python pipelines/fit_efficiency.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai.config import load_config                           # noqa: E402
from stereo_butterflai.photometry import clv, efficiency                   # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402
from stereo_butterflai.runstate import read_ledger                         # noqa: E402

from _w3_common import (atomic_write_table, bin_frames, efficiency_path,   # noqa: E402
                        photometry_dir, shard_dir, stack_path, work_hash)

AFT_PUBLISHED_A = 0.36    # I(mu) = I_c [1 + 0.36 (1 - mu)], the AFT pipeline


def _rotation_stack(whash, pcts, mu_c, lat_c, cfg):
    """Re-stack the shards one Carrington rotation at a time, for the drift test."""
    rows = read_ledger(photometry_dir() / ".clv_done.jsonl", whash)
    shards = []
    for row in rows.values():
        p = shard_dir() / row["shard"]
        if p.exists():
            shards.append(pd.read_parquet(p))
    if not shards:
        return {}
    df = pd.concat(shards, ignore_index=True)
    df["rot_int"] = df["rotation"].astype(int)
    out = {}
    ph = cfg.photometry
    for rot, g in df.groupby("rot_int"):
        try:
            st = clv.stack_frames([g], percentiles=pcts,
                                  min_frames=1, min_pixels=1)
        except ValueError:
            continue
        st["mu_centre"] = mu_c[st["mu_bin"].to_numpy()]
        st["lat_centre"] = lat_c[st["lat_bin"].to_numpy()]
        # A single rotation holds ~54 frames, so the window-level min_frames
        # cannot apply; the fit domain is instead inherited from the shared
        # fit, which is what keeps every rotation's curve comparable.
        out[int(rot)] = st
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-rotations", action="store_true",
                    help="skip the per-rotation drift fits")
    a = ap.parse_args()

    cfg = load_config()
    ph = cfg.photometry
    mu_edges, lat_edges, pcts = bin_frames(cfg)
    mu_c, lat_c = clv.bin_centres(mu_edges), clv.bin_centres(lat_edges)
    whash = work_hash()
    tracer = f"p{int(ph['tracer_percentile'])}"

    stack = pd.read_parquet(stack_path())
    kw = dict(tracer=tracer, min_frames=int(ph["min_frames_per_bin"]),
              min_pixels=int(ph["min_pixels_per_bin"]))
    print(f"stack: {len(stack)} cells, {int(stack.in_fit_domain.sum())} in the fit domain")

    # ---- model selection: lowest order within tolerance of the best -------
    fits, report = {}, []
    for name in ph["model_family"]:
        try:
            m = efficiency.fit_efficiency(stack, model=name, **kw)
        except ValueError as exc:
            print(f"  model {name}: not fitted ({exc})")
            continue
        fits[name] = m
        report.append((name, float(np.mean(m.rms))))
        print(f"  model {name:6s}: mean fractional residual rms {np.mean(m.rms):.5f}")
    if not fits:
        raise SystemExit("no model could be fitted")
    best = min(r[1] for r in report)
    tol = float(ph["model_select_tol"])
    chosen = next(n for n in ph["model_family"]
                  if n in fits and dict(report)[n] <= best * (1 + tol))
    model = fits[chosen]
    print(f"  -> chosen: {chosen} (lowest order within {tol:.0%} of the best rms)")

    # ---- the headline comparison ------------------------------------------
    # Compared against a model fitted IN THE PUBLISHED FORM, not against the
    # chosen model's first coefficient: for a higher-order model that
    # coefficient is the slope at disk centre and is not the published
    # quantity.  Getting this wrong would report a = -0.9 for a band whose
    # limb brightening is real and positive.
    aft = fits.get("aft")
    print("\nmeasured centre-to-limb coefficient, against the one published number")
    print(f"  AFT pipeline (published, 304 A):  a = {AFT_PUBLISHED_A:.2f}")
    print(f"  {'band':>10s} {'a (AFT form)':>13s} {'eps(0.4)':>9s} {'eps(0.2)':>9s}")
    for lc in model.lat_centres:
        a_aft = efficiency.aft_a(aft, lc) if aft is not None else float("nan")
        e4 = model.evaluate(np.array([0.4]), np.array([lc]))[0][0]
        e2 = model.evaluate(np.array([0.2]), np.array([lc]))[0][0]
        print(f"  |lat|{lc:5.1f} {a_aft:+13.3f} {e4:9.3f} {e2:9.3f}")
    if aft is not None:
        print(f"  the AFT FORM ITSELF fits this product poorly: fractional "
              f"residual rms {np.mean(aft.rms):.4f} against "
              f"{np.mean(model.rms):.4f} for {chosen}")

    # ---- per-observer: measured and reported, never applied ---------------
    per_obs = efficiency.fit_per_observer(stack, model=chosen, **kw)
    # The AFT-form coefficient is read from a per-observer AFT-FORM fit; the
    # chosen model's first coefficient is the slope at disk centre and is a
    # different number (see efficiency.aft_a).  Both are reported, named for
    # what they are.
    per_obs_aft = efficiency.fit_per_observer(stack, model="aft", **kw)
    print("\ninter-instrument transform (defect D5) -- MEASURED, NOT APPLIED")
    rows = []
    for name, m in per_obs.items():
        c1 = efficiency.slope_at_disk_centre(m, 0.0)
        a_aft = (efficiency.aft_a(per_obs_aft[name], 0.0)
                 if name in per_obs_aft else float("nan"))
        # The disk-centre tracer value is the offset between instruments; the
        # shared curve's scale is the reference.
        off = float(np.mean(m.scale / model.scale) - 1.0)
        print(f"  {name:9s}: a(eq, AFT form) = {a_aft:+.3f}   slope at disk "
              f"centre {c1:+.3f}   disk-centre offset {off * 100:+.2f}% vs "
              f"the shared curve")
        rows.append({"observer": name, "a_equator_aft_form": a_aft,
                     "slope_at_disk_centre": c1, "offset_frac": off,
                     "rms": float(np.mean(m.rms))})
    spread = (max(r["offset_frac"] for r in rows)
              - min(r["offset_frac"] for r in rows)) if rows else float("nan")
    print(f"  spread across the three instruments: {spread * 100:.2f}%")

    # ---- per-rotation: does the SHAPE drift as the level does? ------------
    drift = pd.DataFrame()
    if not a.no_rotations:
        rots = _rotation_stack(whash, pcts, mu_c, lat_c, cfg)
        recs = []
        for rot, st in sorted(rots.items()):
            try:
                m = efficiency.fit_efficiency(st, model=chosen, tracer=tracer,
                                              min_frames=1, min_pixels=1)
            except (ValueError, np.linalg.LinAlgError):
                continue
            # A shape-INVARIANT summary: epsilon at a fixed mu, not a
            # coefficient.  A polynomial's first coefficient moves around as
            # the higher terms trade against it, so a trend in it is a trend
            # in the parameterisation and not necessarily in the curve.
            recs.append({"rotation": rot,
                         "eps_0p4_eq": float(m.evaluate(np.array([0.4]),
                                                        np.array([2.5]))[0][0]),
                         "eps_0p4_mid": float(m.evaluate(np.array([0.4]),
                                                         np.array([32.5]))[0][0]),
                         "scale_equator": float(m.scale[0]),
                         "rms": float(np.mean(m.rms))})
        drift = pd.DataFrame(recs)
        if len(drift) > 2:
            x = drift.rotation.to_numpy(float)
            x = (x - x.mean()) / max(x.std(), 1e-9)
            y = drift.eps_0p4_eq.to_numpy(float)
            sl, ic = np.polyfit(x, y, 1)
            se = float(np.std(y - (sl * x + ic)) / np.sqrt(len(drift)))
            print(f"\nCLV SHAPE drift across {len(drift)} Carrington rotations "
                  f"(hazard H2 says the LEVEL drifts; does the SHAPE?):")
            print(f"  eps(mu=0.4, equator) = {ic:.3f} {sl:+.4f} per sigma(time), "
                  f"se {se:.4f}  ->  {abs(sl) / max(se, 1e-12):.1f} sigma")
            print(f"  range {y.min():.3f} .. {y.max():.3f}  "
                  f"(scatter {y.std():.3f})")

    # ---- write -------------------------------------------------------------
    df = model.to_frame()
    df["chosen_by"] = f"lowest order within {tol:.0%} of best rms"
    out = atomic_write_table(df, efficiency_path())
    atomic_write_table(pd.DataFrame(rows), photometry_dir() / "efficiency_per_observer.parquet")
    if len(drift):
        atomic_write_table(drift, photometry_dir() / "efficiency_rotations.parquet")
    print(f"\nwrote {out}")

    write_manifest(photometry_dir() / "efficiency.manifest.json", build_manifest(
        step="W3", inputs=[stack_path()], outputs=[out],
        params={"photometry_section_hash": whash, "model": chosen,
                "model_rms": dict(report), "aft_published_a": AFT_PUBLISHED_A,
                "aft_measured_a_equator": (efficiency.aft_a(aft, 0.0)
                                           if aft is not None else None),
                "inter_instrument_spread_frac": spread,
                "eps_unit_at_mu": cfg.preregistered.eps_unit_at_mu,
                "clv_extrapolation": cfg.preregistered.clv_extrapolation,
                "mu_fit_lo": model.mu_fit_lo.tolist(),
                "note": "epsilon(mu, lat), normalised to 1 at disk centre; "
                        "per-observer curves measured and reported but NOT "
                        "applied (hazard H1 morphology)"}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
