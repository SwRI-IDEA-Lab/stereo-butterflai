#!/usr/bin/env python
"""The splitting-probe figure set, light and dark, into output/figures/w6b/.

s01 the saddle depth against its matched control, with the separation
overlap beneath  .  s02 every Arm A statistic as an AUC against each of the
three spatial controls  .  s03 Arm C, the separation rate against its own
scatter  .  s04 Arm B against the epoch-shuffle null  .  s05 growth
asynchrony, transients and the mu check  .  s06 the 304 PNG-against-FITS
gate  .  s07 the temperature sequence.

Each figure is skipped, with a line saying so, if its input has not been
built.  An empty panel would imply a measurement nobody made.

    python pipelines/make_splitting_figures.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai.viz import splitting as viz                     # noqa: E402

from _w6b_common import (channels_path, controls_path,                 # noqa: E402
                         kinematic_path, pairs_path, png_channel_mk,
                         png_gate_path, probe_dir, summary_path,
                         temporal_path)


def _read(p: Path, what: str):
    if not p.exists():
        print(f"  skipped {what}: {p.name} not built yet")
        return None
    return pd.read_parquet(p)


def main() -> int:
    # docs/results/figures/, not output/figures/: output/ is gitignored, so
    # a figure written there is invisible to anyone who clones the repo --
    # which is why the W5 and W6 reports' image links do not resolve.  The
    # note is a deliverable; its figures travel with it.
    out_dir = ROOT / "docs" / "results" / "figures" / "w6b"
    out_dir.mkdir(parents=True, exist_ok=True)
    print("splitting-probe figures")

    sp = _read(pairs_path(), "Arm A")
    ct = _read(controls_path(), "the controls")
    summ = _read(summary_path(), "the signal/control summary")
    kin = _read(kinematic_path(), "Arm C")
    tmp = _read(temporal_path(), "Arm B")
    gate = _read(png_gate_path(), "the PNG/FITS gate")
    ch = _read(channels_path(), "the temperature sequence")
    cad = _read(probe_dir() / "pairs_cadence.parquet", "Arm B at 6 hours")
    rates = _read(probe_dir() / "cadence_null_rates.parquet", "the nulls")
    stest = _read(probe_dir() / "null_self_test.parquet", "null calibration")
    excess = _read(probe_dir() / "cadence_null_excess.parquet", "the excess")
    agree = _read(probe_dir() / "kmas_agreement_ladder.parquet",
                  "the KMAS agreement ladder")
    miss = _read(probe_dir() / "kmas_miss_classified.parquet",
                 "the classified misses")

    verdict = None
    vj = probe_dir() / "png_fits_gate.json"
    if vj.exists():
        verdict = json.loads(vj.read_text())

    made = viz.all_figures(out_dir, cad=cad, rates=rates, self_test=stest,
                           excess=excess, sp=sp, ct=ct, summ=summ, kin=kin,
                           tmp=tmp, gate=gate, verdict=verdict, ch=ch,
                           mk=png_channel_mk, agree=agree, miss=miss)
    for p in made:
        print(f"  wrote {p.relative_to(ROOT)}")
    print(f"{len(made)} files -> {out_dir.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
