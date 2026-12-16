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

from stereo_butterflai.config import (DETECT_SECTIONS, PROMOTION_SECTIONS,
                                      TRACK_SECTIONS, UPGRADE_SECTIONS,
                                      load_config, section_hash)

__all__ = [
    "PREFIX", "work_hash_w4", "work_hash_upgrade", "work_hash_promoted",
    "detect_dir", "catalog_dir", "cells_for", "primary_for", "is_licensed_for",
    "condq_cube_path", "quantile_model_path_w4", "object_shard_dir",
    "licensed_cells", "excluded_cells", "all_cells", "primary_cell",
    "is_licensed", "kmas_csv_path", "promoted_cells", "promoted_primary_cell",
    "is_licensed_promoted", "work_hash_for", "licensed_for", "excluded_for",
    "tracking_choice", "tracking_catalogue", "work_hash_track",
    "catalogue_path",
]

#: Log/state file prefix, so W4's runner files sit beside W1's, W2's and W3's
#: rather than colliding with them.
PREFIX = "w4"


def work_hash_w4() -> str:
    """The ONE W4 work hash.  Never recomputed at a call site."""
    cfg = load_config()
    return section_hash(cfg.raw, DETECT_SECTIONS)


def work_hash_promoted() -> str:
    """The ONE hash for the PROMOTED (adaptive) detection products.

    A fourth key, and each of three products is why.  The baseline keeps
    ``work_hash_w4`` so its 2446 shards stay addressable -- they are the
    evidence behind the gate transfer.  Stage 5 keeps ``work_hash_upgrade``
    so the verdict that licensed this promotion does not need re-running to
    stay readable.  Editing the promoted primary restamps this and nothing
    else.
    """
    cfg = load_config()
    return section_hash(cfg.raw, PROMOTION_SECTIONS)


def work_hash_upgrade() -> str:
    """The ONE stage-5 work hash: ``DETECT_SECTIONS`` plus W3b's second attempt.

    Stage 5's signal-recovery run reads the injected blob and the quantile
    ladder out of ``preregistered.second_attempt``, so a hash that did not
    cover that block would let an edit to the injection pass unnoticed --
    the converse of defect D23 and the same silent fault.  Keeping it separate
    from :func:`work_hash_w4` is the W3b precedent: registering stage 5
    restamps none of stages 1-4.
    """
    cfg = load_config()
    return section_hash(cfg.raw, UPGRADE_SECTIONS)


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


# ------------------------------------------------- the promoted ladder (W4 S9)
def _promo() -> dict:
    promo = load_config().preregistered.promotion
    if not promo:
        raise SystemExit("preregistered.promotion is absent; the adaptive "
                         "detector has not been promoted")
    return promo


def promoted_cells() -> list[tuple[float, float]]:
    """The six adaptive cells, all licensed: the upgrade passed 6 of 6."""
    pr = _promo()
    return ([(float(k), float(a)) for k, a in pr["licensed_cells"]]
            + [(float(k), float(a)) for k, a in pr["excluded_cells"]])


def promoted_primary_cell() -> dict:
    """k = 3.0 / 15 deg2, adaptive, parity.

    k is the PUBLISHED value for 304 A (arXiv:2609.00225 IV.1), taken from
    outside this project's results precisely so that the promoted primary is
    not the cell with the best margin chosen after seeing the margins.
    """
    p = _promo()["primary"]
    return {"rung": float(p["rung"]),
            "min_area_deg2": float(p["min_area_deg2"]),
            "detector": str(p["detector"]), "eps_split": str(p["eps_split"])}


def is_licensed_promoted(k: float, min_area_deg2: float) -> bool:
    lic = {(float(r), float(a)) for r, a in _promo()["licensed_cells"]}
    return (float(k), float(min_area_deg2)) in lic


# --------------------------------------------------------- detector switchers
#: ONE place that answers "which ladder, which primary, which hash" for a
#: detector name, so a stage cannot read the baseline's ladder while writing
#: the adaptive catalogue.  Stages take ``--detector`` and route through here.
def cells_for(detector: str) -> list[tuple[float, float]]:
    return all_cells() if detector == "baseline" else promoted_cells()


def primary_for(detector: str) -> dict:
    return primary_cell() if detector == "baseline" else promoted_primary_cell()


def is_licensed_for(detector: str, rung: float, floor: float) -> bool:
    return (is_licensed(rung, floor) if detector == "baseline"
            else is_licensed_promoted(rung, floor))


def work_hash_for(detector: str) -> str:
    return work_hash_w4() if detector == "baseline" else work_hash_promoted()


def licensed_for(detector: str) -> list[tuple[float, float]]:
    return (licensed_cells() if detector == "baseline"
            else [(float(r), float(a))
                  for r, a in _promo()["licensed_cells"]])


# -------------------------------------------------- what W5 actually tracks
def tracking_choice() -> dict:
    """The PI's 2026-12-16 decision: WHICH catalogue W5 builds tracks from.

    Deliberately NOT ``promoted_primary_cell()``.  The promotion is a verdict
    about an observer-locked systematic, decided by a pre-registered gate; this
    is a choice about completeness, decided by the PI after that gate ran.  The
    two have different right answers because the detectors are better at
    opposite things, and reading one for the other would let a completeness
    measurement silently overturn a gate result.

    W5 imports THIS and nothing else.
    """
    cfg = load_config()
    trk = cfg.preregistered.tracking
    if not trk:
        raise RuntimeError(
            "preregistered.tracking is unset: W5 has no licensed catalogue to "
            "track.  This is a PI decision, not a default.")
    return {"detector": str(trk["detector"]),
            "rung": float(trk["rung"]),
            "min_area_deg2": float(trk["min_area_deg2"]),
            "eps_split": str(trk["eps_split"]),
            "reason": str(trk["reason"])}


def catalogue_path(detector: str, eps_split: str) -> Path:
    """The ONE naming rule for a W4 detection catalogue.

    W5 needs the promoted catalogue too -- as a labelled diagnostic, to answer
    the fragmentation question -- so the rule is parameterised here rather
    than written a second time in a W5 module.  One constant written twice is
    two constants that can drift (defect D22).
    """
    tag = "" if detector == "baseline" else f"{detector}_"
    return catalog_dir() / f"detections_w4_{tag}{eps_split}.parquet"


def tracking_catalogue() -> Path:
    """The catalogue file W5 reads, named from the decision and never guessed."""
    t = tracking_choice()
    return catalogue_path(t["detector"], t["eps_split"])


def work_hash_track() -> str:
    """The ONE hash W5's tracks key on.

    A FIFTH key.  Re-deciding what W5 tracks must restamp the tracks and
    nothing else -- not the promoted catalogue, and not the gate verdict that
    licensed it, both of which were settled before this choice existed.
    """
    return section_hash(load_config().raw, TRACK_SECTIONS)


def excluded_for(detector: str) -> list[tuple[float, float]]:
    return (excluded_cells() if detector == "baseline"
            else [(float(r), float(a))
                  for r, a in _promo()["excluded_cells"]])
