#!/usr/bin/env python
"""The W3b figure set, light and dark, into output/figures/w3b/.

    python pipelines/make_w3b_figures.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai.config import load_config                        # noqa: E402
from stereo_butterflai.photometry import gate, quantile_eps as qe       # noqa: E402
from stereo_butterflai.runstate import read_ledger                      # noqa: E402
from stereo_butterflai.viz import w3b                                   # noqa: E402

from _w3_common import (photometry_dir, quantile_model_path,            # noqa: E402
                        work_hash, work_hash_q)


def observer_profiles(nbins: int) -> dict:
    """Object counts per observer-frame longitude bin, at 1.6x / 4 deg^2."""
    out = {}
    specs = ((".h1_done.jsonl", work_hash(), "h1_shards", "obj_",
              ("raw", "conditioned")),
             (".h1q_done.jsonl", work_hash_q(), "h1q_shards", "objq_",
              ("conditioned_q",)))
    for ledger, whash, sub, _pre, want in specs:
        led = read_ledger(photometry_dir() / ledger, whash)
        if not led:
            continue
        frames = []
        for k in sorted(led, key=int):
            p = photometry_dir() / sub / led[k]["obj_shard"]
            if p.exists():
                frames.append(pd.read_parquet(p))
        if not frames:
            continue
        cat = pd.concat(frames, ignore_index=True)
        cat = cat[(cat.rung == 1.6) & (cat.area_deg2 >= 4)]
        rel = gate.observer_frame_longitude(cat.lon.to_numpy(),
                                            cat.l0.to_numpy())
        for v in want:
            s = rel[(cat.variant == v).to_numpy()]
            if s.size == 0:
                continue
            h, _ = np.histogram(s, bins=nbins, range=(0.0, 360.0))
            out[v] = h / h.mean()
    return out


def main() -> int:
    cfg = load_config()
    pre = cfg.preregistered
    nbins = int(cfg.photometry["gate_lon_bins"])
    # docs/, not output/: the W3b report links to `figures/w3b/`, and this
    # script writing elsewhere is why that link pointed at nothing.
    out_dir = ROOT / "docs/results/figures/w3b"
    out_dir.mkdir(parents=True, exist_ok=True)

    model = qe.QuantileEfficiency.read(quantile_model_path("all"))
    me = (qe.QuantileEfficiency.read(quantile_model_path("even"))
          if quantile_model_path("even").exists() else None)
    mo = (qe.QuantileEfficiency.read(quantile_model_path("odd"))
          if quantile_model_path("odd").exists() else None)

    gp = photometry_dir() / "h1q_gate.parquet"
    rp = photometry_dir() / "h1q_recovery.parquet"
    gtab = pd.read_parquet(gp) if gp.exists() else None
    rec = pd.read_parquet(rp) if rp.exists() else None
    profiles = observer_profiles(nbins) if gp.exists() else {}

    made = w3b.all_figures(model, me, mo, gtab, rec, profiles,
                           float(pre.gate_max_sigma),
                           float(pre.second_attempt["signal_recovery_min"]),
                           out_dir)
    for p in made:
        print(f"  wrote {p}")
    print(f"{len(made)} files in {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
