"""Shared W3 plumbing: paths, the work hash, frame selection, the epsilon model.

THE WORK HASH HAS EXACTLY ONE DEFINITION, HERE.  W2 lost a whole frame manifest
to a split hash -- ``build_tasks`` wrote ledger rows under the ingest section
hash and ``ingest_cube.py`` filtered them back out under the whole-file hash,
so every row was discarded as stale at the moment of assembly and the pipeline
reported "2928 done, 0 failed" over an empty product.  Nothing raised.  The
structural fix was to make the correct hash the DEFAULT that callers cannot
override; W3 follows it from the start, and ``tests/test_photometry.py`` reads
these call sites and fails if any of them passes a hash of its own.
"""

from __future__ import annotations

import hashlib
import os
from pathlib import Path

import numpy as np
import pandas as pd

from stereo_butterflai.config import (PHOTOMETRY_Q_SECTIONS,
                                      PHOTOMETRY_SECTIONS, load_config,
                                      section_hash)

__all__ = ["photometry_dir", "shard_dir", "frames_path", "cube_path",
           "geometry_cube_path", "efficiency_path", "stack_path",
           "conditioned_cube_path", "work_hash", "science_frames",
           "sha256_of", "atomic_write_table", "bin_frames",
           "work_hash_q", "quantile_shard_dir", "quantile_model_path",
           "quantile_bins"]

PREFIX = "w3"


def work_hash() -> str:
    """The ONE photometry work hash.  Never recomputed at a call site."""
    cfg = load_config()
    return section_hash(cfg.raw, PHOTOMETRY_SECTIONS)


def work_hash_q() -> str:
    """The ONE W3b work hash: photometry PLUS the second-attempt block.

    Separate from :func:`work_hash` on purpose.  W3's products must NOT go
    stale because W3b registered new constants -- that is the whole reason
    PHOTOMETRY_SECTIONS names preregistered leaves rather than the block.
    """
    cfg = load_config()
    return section_hash(cfg.raw, PHOTOMETRY_Q_SECTIONS)


def photometry_dir() -> Path:
    d = load_config().path("data_root") / "photometry"
    d.mkdir(parents=True, exist_ok=True)
    return d


def shard_dir() -> Path:
    d = photometry_dir() / "clv_shards"
    d.mkdir(parents=True, exist_ok=True)
    return d


def quantile_shard_dir(injected: bool = False) -> Path:
    d = photometry_dir() / ("clvq_inj_shards" if injected else "clvq_shards")
    d.mkdir(parents=True, exist_ok=True)
    return d


def quantile_model_path(split: str = "all") -> Path:
    return photometry_dir() / f"efficiency_q_{split}.npz"


def quantile_bins(cfg=None):
    """``(quantiles, mu_edges, lat_edges)`` for W3b, from the config.

    The quantile ladder is PRE-REGISTERED (preregistered.second_attempt);
    the mu and latitude binning is W3's existing photometry block, reused so
    the two attempts are compared on the same grid.
    """
    import numpy as np
    from stereo_butterflai.photometry import clv
    cfg = cfg or load_config()
    qs = np.asarray(cfg.preregistered.second_attempt["quantiles"], dtype=float)
    return (qs, clv.bin_edges(cfg.photometry["mu_bins"]),
            clv.bin_edges(cfg.photometry["lat_bins"]))


def cube_path() -> Path:
    return load_config().path("cubes") / "euv304_harvest_0p4.zarr"


def frames_path() -> Path:
    return load_config().path("cubes") / "euv304_harvest_0p4.frames.parquet"


def geometry_cube_path() -> Path:
    return load_config().path("data_root") / "geometry" / "geom_0p4.zarr"


def conditioned_cube_path() -> Path:
    return load_config().path("cubes") / "euv304_cond_0p4.zarr"


def stack_path() -> Path:
    return photometry_dir() / "clv_stack.parquet"


def efficiency_path() -> Path:
    return photometry_dir() / "efficiency.parquet"


def sha256_of(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def atomic_write_table(df: pd.DataFrame, path: str | Path) -> Path:
    """Write a parquet table atomically: temp file, fsync, rename.

    A kill between "truncate" and "written" would otherwise leave a product
    that reads as a valid but WRONG table.  ``os.replace`` is atomic within a
    filesystem, so a reader sees either the old table or the new one.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    df.to_parquet(tmp, index=False)
    with open(tmp, "rb") as fh:
        os.fsync(fh.fileno())
    os.replace(tmp, path)
    return path


def science_frames(*, drop_flagged: bool = False) -> pd.DataFrame:
    """The science-era frame manifest, newest conventions applied.

    ``drop_flagged`` removes the three one-observer frames (defects D14/D15).
    W3's PI decision is to KEEP them and mask their predicted-unobserved wedge
    instead, so only the epsilon FIT passes True here: a frame missing a third
    of the Sun must not shape the centre-to-limb curve, but it must still be
    conditioned, detected on, and counted.
    """
    fr = pd.read_parquet(frames_path())
    fr["t_obs"] = pd.to_datetime(fr["t_obs"], utc=True)
    sci = fr[fr["era"] == "science"].reset_index(drop=True)
    flagged = sci["qc_flags"].apply(
        lambda f: ("partial_coverage" in list(f)) or ("low_signal_wedge" in list(f)))
    sci = sci.assign(one_observer=flagged.to_numpy())
    return sci[~sci.one_observer].reset_index(drop=True) if drop_flagged else sci


def bin_frames(cfg=None):
    """``(mu_edges, lat_edges, percentiles)`` from the config, in one place."""
    from stereo_butterflai.photometry import clv
    cfg = cfg or load_config()
    ph = cfg.photometry
    return (clv.bin_edges(ph["mu_bins"]), clv.bin_edges(ph["lat_bins"]),
            [int(ph["tracer_percentile"])] + [int(q) for q in ph["tracer_variants"]])
