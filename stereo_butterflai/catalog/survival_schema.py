"""The W10 passage-survival schema, validated ON WRITE.

Same argument as ``catalog/schema.py``, ``track_schema.py`` and
``recurrence_schema.py``, one workstream later: a product that is wrong on
disk has already been copied, cited and built on by the time anybody reads
it strictly.  What is new here is what has to be protected, because this is
the project's **headline** product -- the one claim that retires a degeneracy
ButterflAI 2.0 called structural, and therefore the one a reader is most
likely to quote out of its qualifications.

``survived_transit`` IS REFUSED OUTRIGHT
----------------------------------------
The vacuous statistic (defect D26) may not re-enter through W10's own
product.  It reads 1.0000 under both policies by construction, and a table
that carries it beside a real rate invites exactly the comparison that would
destroy the result.  ``recurrence_schema`` refuses ``survived`` for the same
reason and by the same mechanism.

The three rungs must ALL be present
-----------------------------------
``preregistered.survival.definitions`` names three, S2 is primary, and the
other two are its bounds.  A table carrying only the primary would let the
headline be quoted with no bound on either side -- and S1 against S2 is
precisely the measurement's exposure to hazard H3, while S3 against S2 is its
exposure to chance.

``purity`` is required and is NEVER a cut
-----------------------------------------
W6's rule, carried forward.  A complex that carries six regions round the
back has "survived" six passages in S2's sense while meaning none of them.
``clean`` is ``purity == 1`` and was named before the run; the full table is
kept, because deleting the rows the restriction removes would make the
restriction invisible.

The denominator may not have seen past the crossing
---------------------------------------------------
A ``*_at_return`` or ``*_after`` column among the qualifier fields would mean
the denominator was selected on the outcome, which is D26 rebuilt in a new
shape.  :func:`validate` refuses the table rather than trusting the pipeline.
"""

from __future__ import annotations

from collections.abc import Iterable

import pandas as pd

__all__ = ["KEY_COLUMNS", "RUNG_COLUMNS", "validate", "stamp"]

#: Identity of a row: one qualifying Earth-blind passage, under one policy,
#: in one track set, at one rung of the qualifier ladder.
KEY_COLUMNS: tuple[str, ...] = (
    "crossing_id", "policy", "set_tag",
    "area_min_deg2", "min_nodes_before", "min_blind_days",
)

#: The three readings of the numerator.  All three, always.
RUNG_COLUMNS: tuple[str, ...] = (
    "s1_track_identity", "s2_lineage_connectivity", "s3_spatial_recurrence",
)

#: Qualifier fields, every one of which must be knowable BEFORE the crossing.
_QUALIFIER_COLUMNS: tuple[str, ...] = (
    "area_at_crossing", "n_nodes_before",
)


def validate(df: pd.DataFrame, *, policies: Iterable[str],
             primary_definition: str, keep_full_table: bool) -> None:
    """Raise unless this is a survival table the project will stand behind.

    An EMPTY table is allowed and is a RESULT, not a failure: if no passage
    qualifies at any rung of either ladder, that is the finding and the stage
    prints the count either way.  What would be a failure is a zero-row table
    nobody noticed.
    """
    # ---- the vacuous statistic may not come back ------------------------
    for bad in ("survived_transit", "n_far_side_transits", "survived"):
        if bad in df.columns:
            raise ValueError(
                f"a survival table may not carry {bad!r}.  It is vacuous by "
                "construction -- a transit is DEFINED as a far-side run "
                "inside one track, so it reads 1.0000 under both policies "
                "and no data could move it (defect D26, W5 report section "
                "6).  W10 exists to replace its DENOMINATOR; carrying it "
                "here would invite the one comparison that destroys the "
                "result.")

    missing = [c for c in KEY_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"survival table is missing columns: {missing}")

    # ---- all three rungs, or the headline has no bounds -----------------
    absent = [c for c in RUNG_COLUMNS if c not in df.columns]
    if absent:
        raise ValueError(
            f"survival table is missing rungs {absent}.  All three are "
            "pre-registered and all three are reported: S1 against S2 is the "
            "result's exposure to hazard H3, S3 against S2 its exposure to "
            "chance.  A headline with no bound on either side is not one.")
    if primary_definition not in RUNG_COLUMNS:
        raise ValueError(
            f"primary_definition {primary_definition!r} is not one of "
            f"{RUNG_COLUMNS}")

    # ---- purity is required, and it is a column -------------------------
    for c in ("purity", "clean"):
        if c not in df.columns:
            raise ValueError(
                f"survival table is missing {c!r}.  S2 can be satisfied by a "
                "complex that carried six regions round the back, so the "
                "purity distribution travels with the headline (W6's rule, "
                "preregistered.survival.purity_is_a_cut is false).")

    # ---- the denominator may not have seen the outcome ------------------
    leaky = [c for c in df.columns
             if (c.endswith("_at_return") or c.endswith("_after"))
             and c in _QUALIFIER_COLUMNS]
    if leaky:
        raise ValueError(
            f"qualifier columns {leaky} are measured after the crossing.  A "
            "denominator selected on the outcome contains only the passages "
            "identity already survived, which is defect D26 rebuilt in a new "
            "shape (preregistered.survival.qualifier."
            "may_use_post_crossing_information is false).")

    if len(df) == 0:
        return                      # a legitimately empty population

    # ---- both policies, wherever either appears -------------------------
    want = set(policies)
    got = set(df["policy"].astype(str).unique())
    if not want.issubset(got):
        raise ValueError(
            f"survival table carries policies {sorted(got)} but "
            f"{sorted(want)} are pre-registered.  Hazard H3 can decide the "
            "answer -- the two policies differ by a factor 4 in completed "
            "transits -- so publishing one alone would put a free parameter "
            "under the headline.")

    # ---- clean is purity == 1, and the full table is kept ---------------
    clean = df["clean"].astype(bool).to_numpy()
    pure = (df["purity"].astype(int).to_numpy() == 1)
    if not (clean == pure).all():
        raise ValueError(
            "`clean` must be exactly `purity == 1`; the two disagree on "
            f"{int((clean != pure).sum())} rows.")
    if keep_full_table and clean.all() and len(df) > 1:
        raise ValueError(
            "every row is clean, which means the unclean rows were DROPPED. "
            "keep_full_table is true: purity is a column, never a cut, and "
            "a restriction whose removed rows are invisible cannot be "
            "assessed (W4's licensed=False precedent).")

    for c in RUNG_COLUMNS:
        if df[c].dtype != bool:
            raise ValueError(f"rung column {c!r} must be boolean, not "
                             f"{df[c].dtype}")


def stamp(df: pd.DataFrame, *, set_tag: str, work_hash: str) -> pd.DataFrame:
    """Attach the provenance every published row carries."""
    out = df.copy()
    out["set_tag"] = str(set_tag)
    out["work_hash"] = str(work_hash)
    return out
