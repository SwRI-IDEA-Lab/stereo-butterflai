"""Shared helpers for the W6 cross-link stages.

ONE work hash, ONE set of paths, ONE answer to "which track sets does W6
cross-link", in one place.  That is the W2 section 8 lesson that ``_w4_common``
and ``_w5_common`` already encode: where the writer and the reader of a ledger
computed a hash separately they drifted apart and silently produced a zero-row
manifest with nothing going red.

ONE HASH, AND IT IS W6's OWN
----------------------------
Everything W6 writes keys on :func:`work_hash_crosslink`, which covers
``CROSSLINK_SECTIONS`` -- ``TRACK_SECTIONS`` plus
``preregistered.crosslink``.  Two properties, both checkable:

* W6 reads W5's tracks, so re-deciding *what* or *how* W5 tracks restamps W6.
  Keying W6 on the cross-link block alone would be a stage keyed on a hash
  that does not cover something it reads -- the converse of defect D23.
* Editing a cross-link rule restamps W6 and NOTHING else.  Not the 18 track
  sets, not W4's 2446 shards, not the gate verdict.  ``verify_w6.py`` checks
  both directions.

W6 NEVER NAMES A CATALOGUE FILE
-------------------------------
Which catalogue is tracked is ``preregistered.tracking``, read through
``_w4_common.tracking_catalogue()``; which track sets exist is
``_w5_common.track_sets()``.  W6 adds no opinion of its own about either.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai.config import (CROSSLINK_SECTIONS, load_config,  # noqa: E402
                                      section_hash)

from _w4_common import catalog_dir, kmas_csv_path                       # noqa: E402
from _w5_common import (primary_track_set, set_tag, track_dir,          # noqa: E402
                        track_sets, tracker)

__all__ = [
    "PREFIX", "work_hash_crosslink", "crosslink", "xl_dir",
    "kmas_clean_path", "observing_days_path", "links_path",
    "recurrence_path", "recurrence_clean_path", "score_path",
    "calibration_path", "leakage_path", "leakage_profile_path",
    "drift_mu_path", "drift_corrected_path", "separation_path",
    "crosslink_sets", "primary_crosslink_set", "mu_bins", "set_tag",
    "primary_track_set", "track_sets", "tracker", "kmas_csv_path",
    "catalog_dir",
]

#: Log/state file prefix, so W6's runner files sit beside W1-W5's.
PREFIX = "w6"


def work_hash_crosslink() -> str:
    """The ONE W6 work hash.  Never recomputed at a call site."""
    return section_hash(load_config().raw, CROSSLINK_SECTIONS)


def crosslink() -> dict:
    """The pre-registered cross-link rules.  Never defaulted at a call site."""
    xl = load_config().preregistered.crosslink
    if not xl:
        raise SystemExit(
            "preregistered.crosslink is unset: W6 has no pre-registered match "
            "rule, D6 repair, recurrence rule or score definition.  That is a "
            "pre-registration, not a default.")
    return xl


# ------------------------------------------------------------------ paths
def xl_dir() -> Path:
    d = load_config().path("data_root") / "crosslink"
    d.mkdir(parents=True, exist_ok=True)
    return d


def kmas_clean_path() -> Path:
    """The repaired KMAS group-day table: D29 marked, D6 split into uids."""
    return xl_dir() / "kmas_repaired_w6.parquet"


def observing_days_path() -> Path:
    """The exposure record OUTLINE section 0 asks for, before any rate."""
    return xl_dir() / "kmas_observing_days_w6.parquet"


def links_path() -> Path:
    """The cross-link: one row per (group-day, track set)."""
    return catalog_dir() / "kmas_links_w6.parquet"


def recurrence_path() -> Path:
    """The FULL recurrence table, purity column and all."""
    return catalog_dir() / "kmas_recurrence_w6.parquet"


def recurrence_clean_path() -> Path:
    """The PUBLISHED subset: purity == 1, named in the pre-registration."""
    return catalog_dir() / "kmas_recurrence_clean_w6.parquet"


def score_path() -> Path:
    return catalog_dir() / "sunspot_score_w6.parquet"


def calibration_path() -> Path:
    return xl_dir() / "score_calibration_w6.parquet"


def leakage_path() -> Path:
    return xl_dir() / "score_leakage_w6.parquet"


def leakage_profile_path() -> Path:
    return xl_dir() / "score_leakage_profile_w6.parquet"


def drift_mu_path() -> Path:
    return xl_dir() / "drift_mu_correction_w6.parquet"


def drift_corrected_path() -> Path:
    return xl_dir() / "drift_profile_corrected_w6.parquet"


def separation_path() -> Path:
    return xl_dir() / "law_separation_w6.parquet"


# ------------------------------------------------------- which track sets
def crosslink_sets() -> list[dict]:
    """Every track set W6 cross-links, in W5's own order.

    ALL EIGHTEEN, including the six promoted-detector sets W5 labelled
    ``diagnostic``.  They already exist, and W5 section 9 measured that 72.17%
    of blended baseline objects resolve into two or more separate promoted
    tracks -- which makes the promoted detector plausibly the PURER instrument
    for a recurrence assertion.  Cross-linking it costs one loop and may never
    make it the product: ``preregistered.tracking`` names the baseline, and a
    diagnostic row stays labelled diagnostic all the way to the report.
    """
    return track_sets()


def primary_crosslink_set() -> dict:
    """The product of record: W5's primary track set, and no other."""
    return primary_track_set()


def mu_bins() -> np.ndarray:
    """Emission-angle bins, shared by recall, calibration and the drift fit.

    One definition, so the completeness curve, the score's calibration curve
    and the drift systematic are all reported against the SAME axis and can be
    laid over one another.  Three separately chosen binnings would make three
    curves that cannot be compared.
    """
    return np.asarray(crosslink()["drift_mu"]["mu_bins"], dtype=float)
