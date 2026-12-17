"""Shared helpers for the W10 survival stages.

ONE work hash, ONE set of paths, ONE answer to "which track sets does W10
measure", in one place -- the W2 section 8 lesson that ``_w4_common``,
``_w5_common`` and ``_w6_common`` already encode.

ONE HASH, AND IT KEYS ON THE TRACKS, NOT THE CROSS-LINK
-------------------------------------------------------
:func:`work_hash_survival` covers ``SURVIVAL_SECTIONS`` -- ``TRACK_SECTIONS``
plus the dotted leaf ``preregistered.survival``.  **W10 reads no KMAS
quantity at any point**: the far side is where Headline A lives and the
sunspot record cannot reach it, so hard rule 8 and PI decision D4 do not bite
here.  Keying W10 on ``CROSSLINK_SECTIONS`` would assert a dependency that
does not exist, which is defect D23's converse.

W10 NEVER NAMES A CATALOGUE FILE
--------------------------------
Which catalogue is tracked is ``preregistered.tracking``; which track sets
exist is ``_w5_common.track_sets()``.  W10 adds no opinion of its own.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai.config import (SURVIVAL_SECTIONS, load_config,  # noqa: E402
                                      section_hash)

from _w3_common import science_frames                                  # noqa: E402
from _w5_common import (primary_track_set, set_tag, track_dir,         # noqa: E402
                        track_sets, tracker)

__all__ = [
    "PREFIX", "WEDGE_DATES", "work_hash_survival", "survival", "sv_dir",
    "passages_path", "survival_path", "survival_clean_path",
    "gate_path", "nulls_path", "earth_equivalent_path",
    "qualifier_ladder", "measured_sets", "ladder_sets", "headline_set",
    "s3_calibration_path", "l0_and_time",
    "wedge_positions",
    "primary_track_set", "set_tag", "track_sets", "tracker", "track_dir",
]

#: Log/state file prefix, so W10's runner files sit beside W1-W6's.
PREFIX = "w10"

#: Three science frames where an observer's whole wedge is blanked -- W3
#: decision D2 masks it and keeps the frame (D14/D15).  A crossing on one of
#: these is flagged and the gate is reported with and without them.
WEDGE_DATES = ("2011-10-27", "2012-03-25", "2013-03-11")


def work_hash_survival() -> str:
    """The ONE W10 work hash.  Never recomputed at a call site."""
    return section_hash(load_config().raw, SURVIVAL_SECTIONS)


def survival() -> dict:
    """The pre-registered Headline A rules.  Never defaulted at a call site."""
    sv = load_config().preregistered.survival
    if not sv:
        raise SystemExit(
            "preregistered.survival is unset: W10 has no pre-registered "
            "passage definition, qualifier, survival ladder, gate or null. "
            "That is a pre-registration, not a default.")
    return sv


# ------------------------------------------------------------------ paths
def sv_dir() -> Path:
    d = load_config().path("data_root") / "survival"
    d.mkdir(parents=True, exist_ok=True)
    return d


def passages_path() -> Path:
    """The DENOMINATOR: every qualifying Earth-blind passage."""
    return sv_dir() / "passages_w10.parquet"


def survival_path() -> Path:
    """The FULL survival table: three rungs, purity column and all."""
    return sv_dir() / "survival_w10.parquet"


def survival_clean_path() -> Path:
    """The published subset: purity == 1, named in the pre-registration."""
    return sv_dir() / "survival_clean_w10.parquet"


def gate_path() -> Path:
    return sv_dir() / "terminator_gate_w10.parquet"


def nulls_path() -> Path:
    return sv_dir() / "survival_nulls_w10.parquet"


def earth_equivalent_path() -> Path:
    return sv_dir() / "earth_equivalent_w10.parquet"


# ------------------------------------------------------------------ the ladders
def qualifier_ladder() -> list[tuple[float, int, float]]:
    """``(area_min_deg2, min_nodes_before, min_blind_days)``, primary FIRST.

    The full cross would be 4 x 4 x 4 = 64 cells of mostly redundant
    information.  W5's ``track_sets`` precedent is taken instead: the CROSS,
    not the grid -- the primary cell, then each ladder swept with the other
    two held at their primary value.  Every rung is therefore reported and
    the qualifier is visible, without multiplying the ladders together.
    """
    sv = survival()
    q, ps = sv["qualifier"], sv["passage"]
    a0 = float(q["area_min_deg2"])
    n0 = int(q["min_nodes_before"])
    b0 = float(ps["min_blind_days"])

    out: list[tuple[float, int, float]] = [(a0, n0, b0)]
    seen = {(a0, n0, b0)}

    def add(cell):
        if cell not in seen:
            seen.add(cell)
            out.append(cell)

    for a in q["area_min_deg2_ladder"]:
        add((float(a), n0, b0))
    for n in q["min_nodes_before_ladder"]:
        add((a0, int(n), b0))
    for b in ps["min_blind_days_ladder"]:
        add((a0, n0, float(b)))
    return out


def measured_sets() -> list[dict]:
    """The product set first, then the promoted sets as the BLENDING arm.

    PI, 2026-12-16: both track sets, baseline primary.  Blended envelopes
    merge/split ~2x as often and live 3 nodes against 9, and the promoted
    detector already resolves 72.17% of blended objects into >= 2 separate
    tracks -- so running both turns the project's largest known confounder
    on returns from an assumption into a measurement.  **If the two
    disagree, that disagreement IS the result** and is reported as one.
    """
    prim = primary_track_set()
    # The promoted detector's OWN primary cell (k = 3.0 / 15 deg2, the cell
    # stage 5's gate promoted), not all six of its cells: the other five are
    # the threshold-ladder arm of null 1, not a second headline.
    want = (3.0, 15.0)
    other = [ts for ts in track_sets()
             if ts["detector"] != prim["detector"]
             and (ts["rung"], ts["min_area_deg2"]) == want
             and ts["rotation_law"] == prim["rotation_law"]
             and ts["max_gap_frames"] == prim["max_gap_frames"]]
    return [prim] + other


def headline_set() -> dict:
    """Which set carries the headline.  READ FROM CONFIG, never hard-coded.

    PI, 2026-12-16, AFTER the terminator gate ran and said so in config:
    the gate failed on the baseline set and passed on the promoted one, so
    the headline moves to the set whose deaths are not viewpoint-dependent
    and the baseline is published in full as the contaminated comparison.
    ``preregistered.survival.gate_verdict`` is the record.
    """
    sv = survival()
    want = str((sv.get("gate_verdict") or {}).get("headline_set",
                                                  "baseline_primary"))
    sets = measured_sets()
    if want == "promoted_primary":
        for ts in sets[1:]:
            return ts
        raise SystemExit("gate_verdict names the promoted set as the "
                         "headline, but no promoted set was measured")
    return sets[0]


def s3_calibration_path() -> Path:
    """Where S3's DERIVED tolerance is recorded.

    ``preregistered.survival.s3.tolerance_*`` stay null in config: the
    tolerance is derived from the place-matched null at
    ``chance_match_target`` and is never set by hand, so the number lives
    in a product with a manifest rather than in the registration it was
    derived under.
    """
    return sv_dir() / "s3_tolerance_w10.parquet"


def ladder_sets() -> list[dict]:
    """Null 1's sweep: every set W5 built, at the reference law and beyond.

    OUTLINE's prescription for Headline A, verbatim -- *show that measured
    survival is not an artifact of merge/split policy or threshold, by
    reporting it across the threshold ladder*.  A survival rate that moves
    with the gap horizon is a statement about ``max_gap_frames``, and is
    reported as one.
    """
    return list(track_sets())


# ------------------------------------------------------------------ geometry
def l0_and_time() -> tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    """``(frames, l0_deg, t_days)`` per science-frame POSITION.

    Indexed by position in the science-frame table, NOT by ``frame_index``:
    the label cube has 2446 positions where the contrast and geometry cubes
    have 2928 frames, and conflating the two is a real bug this project has
    already made once.

    ``L0`` comes from W2's ephemeris via ``condition_cube.observer_wide``,
    never from
    ``grid.L0_closed_form``, whose error is a ~1.4 deg ANNUAL oscillation
    (defect D9, hard rule 11).
    """
    from condition_cube import observer_wide

    frames = science_frames().reset_index(drop=True)[["frame_index", "t_obs"]]
    w = observer_wide()[["t_obs", "carr_lon|Earth"]]
    m = frames.merge(w, on="t_obs", how="left")
    if m["carr_lon|Earth"].isna().any():
        raise SystemExit("a science frame has no ephemeris row; W2's "
                         "observers.parquet does not cover the science window")
    l0 = m["carr_lon|Earth"].to_numpy(dtype=float)
    t = pd.to_datetime(frames["t_obs"], utc=True)
    t_days = ((t - t.iloc[0]).dt.total_seconds() / 86400.0).to_numpy(float)
    return frames, l0, t_days


def wedge_positions(frames: pd.DataFrame) -> frozenset[int]:
    return frozenset(i for i, t in enumerate(frames["t_obs"])
                     if str(t)[:10] in WEDGE_DATES)
