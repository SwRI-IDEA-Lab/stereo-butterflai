"""Shared helpers for the W5 tracking stages.

ONE work hash, ONE track-set grid, ONE set of paths, in one place -- the W2
section 8 lesson that W4's ``_w4_common`` already encodes: where the writer and
the reader of a ledger computed a hash separately, they drifted apart and
silently produced a zero-row manifest with nothing going red.

WHICH CATALOGUE W5 TRACKS IS NOT DECIDED HERE.  It is read from
``preregistered.tracking`` through ``_w4_common.tracking_catalogue()``, the
PI's decision of 2026-12-16, and **no W5 module may contain a catalogue
filename** -- ``verify_w5.py`` reads the source to check.

TWO HASHES, AND THE SPLIT IS DEFECT D23's
-----------------------------------------
* The **label cubes** key on ``work_hash_for(detector)`` -- W4's own detect or
  promotion hash.  They re-derive W4's detector at W4's cells and read nothing
  in ``preregistered.tracker``.  Keying them on the tracker hash would mean
  that editing the gap horizon declared 2446 correct label maps stale, which
  is defect **D23** exactly: a stage keyed on sections it does not read,
  reporting correct products as missing.
* The **lineage, tracks and drift** key on ``work_hash_track()``, which covers
  ``preregistered.tracking``, ``preregistered.tracker`` and the three rotation
  leaves -- everything the tracker actually reads, and nothing it does not.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai.config import load_config                      # noqa: E402

from _w4_common import (catalog_dir, catalogue_path, licensed_cells,  # noqa: E402
                        primary_cell, promoted_cells,
                        promoted_primary_cell, tracking_catalogue,
                        tracking_choice, work_hash_for, work_hash_track)

__all__ = [
    "PREFIX", "track_dir", "label_cube_path", "cell_key", "cells_for_cube",
    "tracker", "track_sets", "primary_track_set", "primary_key",
    "nodes_path", "edges_path", "tracks_path", "drift_path",
    "drift_profile_path", "events_path",
    "event_profile_path", "scores_path", "blending_path",
    "blinded_path",
    "lat_bins", "set_tag", "work_hash_track", "work_hash_for",
    "tracking_catalogue", "tracking_choice", "catalog_dir",
    "catalogue_path",
]

#: Log/state file prefix, so W5's runner files sit beside W1-W4's.
PREFIX = "w5"


def tracker() -> dict:
    """The pre-registered tracker rules.  Never defaulted at a call site."""
    trkr = load_config().preregistered.tracker
    if not trkr:
        raise SystemExit(
            "preregistered.tracker is unset: W5 has no pre-registered "
            "association rule, gap horizon or identity policy.  That is a "
            "pre-registration, not a default.")
    return trkr


# ------------------------------------------------------------------ paths
def track_dir() -> Path:
    d = load_config().path("data_root") / "track"
    d.mkdir(parents=True, exist_ok=True)
    return d


def label_cube_path(detector: str, split: str) -> Path:
    return track_dir() / f"labels_{detector}_{split}.zarr"


def nodes_path() -> Path:
    return catalog_dir() / "lineage_nodes_w5.parquet"


def edges_path() -> Path:
    return catalog_dir() / "lineage_edges_w5.parquet"


def tracks_path() -> Path:
    return catalog_dir() / "tracks_w5.parquet"


def drift_path() -> Path:
    return track_dir() / "drift_tracks_w5.parquet"


def drift_profile_path() -> Path:
    return track_dir() / "drift_profile_w5.parquet"


def events_path() -> Path:
    return track_dir() / "event_longitude_w5.parquet"


def event_profile_path() -> Path:
    return track_dir() / "event_profile_w5.parquet"


def scores_path() -> Path:
    return track_dir() / "lineage_scores_w5.parquet"


def blending_path() -> Path:
    return track_dir() / "blending_in_tracks_w5.parquet"


def blinded_path() -> Path:
    return track_dir() / "blinded_control_w5.parquet"


# ------------------------------------------------------------ the ladder
def cell_key(detector: str, rung: float, floor: float) -> str:
    """A stable, readable name for a (rung, floor) cell.

    ``k`` is prefixed for the adaptive detector because its rung is a SIGMA
    MULTIPLIER, not a multiple of the quiet Sun.  Writing both as bare numbers
    would let ``1.9`` and ``3.0`` sit in one column meaning different things,
    which is how the two catalogues' 40-point completeness gap gets mixed up.
    """
    tag = "" if detector == "baseline" else "k"
    return f"{tag}{float(rung):g}x{float(floor):g}"


def cells_for_cube(detector: str) -> list[tuple[float, float]]:
    """Which cells the label cube holds for a detector.

    The baseline cube holds the five LICENSED cells and NOT 1.6x / 4 deg2,
    which W3b's gate excluded: no statistic may default to it, and the surest
    way to keep it out of a statistic is to not materialise its footprints.
    It stays in the W4 catalogue with ``licensed = False``, where the
    restriction remains visible and auditable.
    """
    return (licensed_cells() if detector == "baseline" else promoted_cells())


def lat_bins() -> np.ndarray:
    """Latitude bins for the drift profile: 5 deg over the activity belts."""
    return np.arange(-45.0, 45.0 + 1e-9, 5.0)


# ------------------------------------------------------- the track sets
def _base(choice: dict) -> tuple[float, float]:
    return float(choice["rung"]), float(choice["min_area_deg2"])


def track_sets() -> list[dict]:
    """Every track set W5 builds, in a stable order, with its role.

    THE CROSS, NOT THE FULL GRID.  Both sensitivities OUTLINE demands are
    covered without multiplying them together:

    * the PRIMARY cell under all four pre-registered rotation laws;
    * all five LICENSED baseline cells under the reference law;
    * the primary cell at every rung of the pre-registered gap ladder;
    * and, as a labelled DIAGNOSTIC, the promoted detector's six cells --
      which is how ``docs/notes/fragmentation.md`` gets its answer without
      implementing a splitting rule and without letting a near-side statistic
      choose a detector (hard rule 8, decision D4).

    Exactly one entry is ``primary``, and it is the one
    ``preregistered.tracking`` and ``preregistered.tracker`` jointly name.
    """
    cfg = load_config()
    trkr = tracker()
    choice = tracking_choice()
    det = str(choice["detector"])
    split = str(choice["eps_split"])
    rung, floor = _base(choice)
    ref_law = str(trkr["rotation_law"])
    gap = int(trkr["max_gap_frames"])
    laws = tuple(cfg.preregistered.rotation_laws)

    out: list[dict] = []
    seen: set[tuple] = set()

    def add(detector, r, f, eps, law, g, role):
        key = (detector, float(r), float(f), eps, law, int(g))
        if key in seen:
            return
        seen.add(key)
        is_primary = (detector == det and float(r) == rung
                      and float(f) == floor and eps == split
                      and law == ref_law and int(g) == gap)
        out.append({"detector": detector, "rung": float(r),
                    "min_area_deg2": float(f), "eps_split": eps,
                    "rotation_law": law, "max_gap_frames": int(g),
                    "role": "product" if is_primary else role,
                    "primary": is_primary})

    # 1. the product, and the rotation-law sensitivity around it
    for law in laws:
        add(det, rung, floor, split, law, gap, "sensitivity")
    # 2. the threshold-ladder sensitivity, at the reference law
    for r, f in cells_for_cube(det):
        add(det, r, f, split, ref_law, gap, "sensitivity")
    # 3. the gap-horizon sensitivity, at the primary cell and reference law
    for g in [int(x) for x in trkr["gap_ladder"]]:
        add(det, rung, floor, split, ref_law, g, "sensitivity")
    # 4. the promoted detector, as a labelled diagnostic -- never the product
    other = "adaptive" if det == "baseline" else "baseline"
    for r, f in cells_for_cube(other):
        add(other, r, f, split, ref_law, gap, "diagnostic")
    return out


def primary_track_set() -> dict:
    for ts in track_sets():
        if ts["primary"]:
            return ts
    raise SystemExit("no primary track set: preregistered.tracking and "
                     "preregistered.tracker disagree about the primary cell")


def primary_key() -> dict:
    """What ``catalog/track_schema.validate`` checks the primary against."""
    ts = primary_track_set()
    return {"detector": ts["detector"], "rung": ts["rung"],
            "min_area_deg2": ts["min_area_deg2"],
            "eps_split": ts["eps_split"],
            "rotation_law": ts["rotation_law"],
            "max_gap_frames": ts["max_gap_frames"],
            "policy": str(tracker()["identity_policy"]),
            "role": "product"}


def set_tag(ts: dict) -> str:
    """A filesystem- and ledger-safe name for one track set."""
    return (f"{ts['detector']}_{cell_key(ts['detector'], ts['rung'], ts['min_area_deg2'])}"
            f"_{ts['eps_split']}_{ts['rotation_law']}_g{ts['max_gap_frames']}")
