"""Shared helpers for the W4 detection stages.

ONE work hash, ONE set of paths, in one place.  W2 section 8 is the reason:
there the writer and the reader of a ledger computed the hash separately, drifted
apart, and silently produced a zero-row manifest with nothing going red.  A
test reads the W4 pipeline call sites and fails if any of them computes its own.

W4 keys on :func:`work_hash_w4`, which hashes ``DETECT_SECTIONS``.  That tuple
deliberately omits ``photometry`` and ``geometry``: a re-fit of epsilon must
not restamp a finished catalogue.  Which epsilon was actually used is recorded
as an input sha256 in each manifest instead, which is a stronger statement than
a hash of the settings that produced it.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai.config import DETECT_SECTIONS, load_config, section_hash

__all__ = [
    "PREFIX", "work_hash_w4", "detect_dir", "catalog_dir",
    "condq_cube_path", "quantile_model_path_w4", "object_shard_dir",
    "licensed_cells", "excluded_cells", "all_cells", "primary_cell",
    "is_licensed", "kmas_csv_path",
]

#: Log/state file prefix, so W4's runner files sit beside W1's, W2's and W3's
#: rather than colliding with them.
PREFIX = "w4"


def work_hash_w4() -> str:
    """The ONE W4 work hash.  Never recomputed at a call site."""
    cfg = load_config()
    return section_hash(cfg.raw, DETECT_SECTIONS)


# ----------------------------------------------------------------- paths
def detect_dir() -> Path:
    d = load_config().path("data_root") / "detect"
    d.mkdir(parents=True, exist_ok=True)
    return d


def catalog_dir() -> Path:
    """Where the catalogue lands: ``paths.catalog``, and nowhere else.

    The config has named this directory since W0.  Hard-coding
    ``data_root/catalog`` here instead would put the project's headline
    deliverable somewhere the config does not point at -- the same
    two-paths-that-drift fault that `references.kmas_csv` exists to avoid.
    """
    d = load_config().path("catalog")
    d.mkdir(parents=True, exist_ok=True)
    return d


def object_shard_dir() -> Path:
    d = detect_dir() / "obj_shards"
    d.mkdir(parents=True, exist_ok=True)
    return d


def condq_cube_path(split: str) -> Path:
    """The brightness-dependent conditioned cube for ``parity`` or ``all``.

    ``parity`` is PRIMARY: it is the field the W3b gate actually scored, with
    each frame conditioned by the model fitted on the OTHER half of the
    Carrington rotations.  ``all`` is the robustness variant (PI decision D2).
    """
    cfg = load_config()
    key = {"parity": "cube_parity", "all": "cube_all"}[split]
    return cfg.path("cubes") / cfg.detect[key]


def quantile_model_path_w4(split: str) -> Path:
    """W3b's fitted ``a(lat, q)`` models, read-only here.

    ``split`` is ``all``, ``even`` or ``odd`` -- named for the data the model
    SAW, not for where it is applied.  :func:`model_for_rotation` does the swap.
    """
    from _w3_common import quantile_model_path
    return quantile_model_path(split)


def kmas_csv_path() -> Path:
    """The external sunspot reference.  Read-only, never modified."""
    return Path(load_config().references["kmas_csv"])


# ------------------------------------------------- the pre-registered ladder
def _det() -> dict:
    return load_config().preregistered.detection


def licensed_cells() -> list[tuple[float, float]]:
    """The five cells W3b's gate licensed, as ``(rung, min_area_deg2)``."""
    return [(float(r), float(a)) for r, a in _det()["licensed_cells"]]


def excluded_cells() -> list[tuple[float, float]]:
    """1.6x / 4 deg2, which failed at 1.60 sigma.

    Detected and written with ``licensed = False``, never deleted: deleting it
    would make the restriction invisible in the product and unauditable in W8.
    """
    return [(float(r), float(a)) for r, a in _det()["excluded_cells"]]


def all_cells() -> list[tuple[float, float]]:
    """Every cell W4 detects at, licensed first, in a stable order."""
    return licensed_cells() + excluded_cells()


def primary_cell() -> dict:
    """The one cell W5 tracks: rung, area floor, detector and epsilon split."""
    p = _det()["primary"]
    return {"rung": float(p["rung"]), "min_area_deg2": float(p["min_area_deg2"]),
            "detector": str(p["detector"]), "eps_split": str(p["eps_split"])}


def is_licensed(rung: float, min_area_deg2: float) -> bool:
    return (float(rung), float(min_area_deg2)) in set(licensed_cells())
