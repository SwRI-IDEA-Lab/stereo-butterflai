"""The W6 recurrence-linkage schema, validated ON WRITE.

Same argument as ``catalog/schema.py`` and ``catalog/track_schema.py``, one
workstream later: a product that is wrong on disk has already been copied,
cited and built on by the time anybody reads it strictly.  What is new here is
what has to be protected, and this product is the most exposed one the project
has released so far -- it makes an assertion ABOUT SOMEONE ELSE'S CATALOGUE.

``policy``
    Both pre-registered identity policies must be present wherever either is.
    Asserting that two sunspot groups are one region under a single policy
    would put a free parameter under a published data product, and hazard H3
    says the policy can decide the answer: ``strict`` and ``dominant_parent``
    differ by a factor 5.4 in the longest lifetime they produce.

``clean`` and ``purity``
    ``clean`` is ``purity == 1``, and it is the PUBLISHED subset
    (``preregistered.crosslink.recurrence.published_subset``), named before
    the run.  The full table is kept, because deleting the rows the
    restriction removes would make the restriction invisible -- the argument
    that keeps 1.6x / 4 deg2 in the W4 catalogue with ``licensed`` false.
    :func:`validate` refuses a table where the two disagree, and refuses one
    where every row is clean *because the unclean rows were dropped*.

``rotations_apart``
    At least the pre-registered minimum.  A "recurrence" inside one rotation
    is the group KMAS was already tracking, not a repaired identity.

``is_survival_statistic``
    Never a column, and never derivable.  A link exists only where identity
    ALREADY carried; the failures produce no link at all, exactly as they
    produce no transit.  That is defect D26 and the schema docstring is one of
    the three places it is written down.
"""

from __future__ import annotations

from typing import Iterable

import pandas as pd

__all__ = ["KEY_COLUMNS", "validate", "stamp"]

#: What identifies WHICH assertion a row is.
KEY_COLUMNS: tuple[str, ...] = (
    "set_tag", "detector", "rung", "min_area_deg2", "policy",
    "uid_a", "uid_b", "track_id",
)


def stamp(df: pd.DataFrame, *, set_tag: str, detector: str, rung: float,
          min_area_deg2: float) -> pd.DataFrame:
    """Attach the track-set key to every row of one run's output."""
    out = df.copy()
    out["set_tag"] = str(set_tag)
    out["detector"] = str(detector)
    out["rung"] = float(rung)
    out["min_area_deg2"] = float(min_area_deg2)
    return out


def validate(df: pd.DataFrame, *, policies: Iterable[str],
             min_rotations_apart: float, keep_full_table: bool) -> None:
    """Raise unless this is a recurrence table the project will stand behind.

    An EMPTY table is explicitly allowed, and that is deliberate.  48
    rotations is thin, and only a track that both carries a sunspot group and
    survives a rotation can contribute; a small or empty product is a RESULT
    and is reported as one.  The W2 section 8 "zero rows is a failure mode"
    rule does not apply to a table whose population may legitimately be zero
    -- what would be a failure is a zero-row table nobody noticed, and the
    stage prints the count either way.
    """
    missing = [c for c in KEY_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"recurrence table is missing columns: {missing}")
    for c in ("purity", "clean", "rotations_apart", "either_id_reused"):
        if c not in df.columns:
            raise ValueError(f"recurrence table is missing {c!r}")

    if "is_survival_statistic" in df.columns or "survived" in df.columns:
        raise ValueError(
            "a recurrence table may not carry a survival column.  A link "
            "exists only where identity ALREADY carried across the passage, "
            "so it cannot count the failures -- defect D26 (W5 report "
            "section 6).  A real survival denominator is a pre-registration "
            "decision and the Headline A claim is W10's.")

    if len(df) == 0:
        return                      # a legitimately empty population

    want = set(policies)
    got = set(df["policy"].unique())
    if not want <= got:
        raise ValueError(
            f"policies {sorted(want - got)} are missing.  A recurrence "
            "assertion must be quotable under BOTH pre-registered identity "
            "policies; publishing one alone puts a free parameter under a "
            "data product other people will cite.")

    bad = df.loc[df["rotations_apart"].astype(float)
                 < float(min_rotations_apart)]
    if len(bad):
        raise ValueError(
            f"{len(bad)} rows are closer than {min_rotations_apart} "
            "rotations.  A 'recurrence' inside one rotation is the group "
            "KMAS was already tracking, not a repaired identity.")

    disagree = df["clean"].astype(bool) != (df["purity"].astype(int) == 1)
    if disagree.any():
        raise ValueError(
            f"{int(disagree.sum())} rows have `clean` disagreeing with "
            "`purity == 1`.  `clean` is the pre-registered published subset "
            "and must be derivable from the purity column, or the "
            "restriction is not auditable.")

    if keep_full_table and bool(df["clean"].all()) and len(df) > 1:
        raise ValueError(
            "every row is clean, which means the unclean rows were dropped "
            "before writing.  keep_full_table is true precisely so the "
            "restriction stays visible: the published product is the clean "
            "SUBSET of a table that still contains the rest.")

    if (df["uid_a"].astype(str) == df["uid_b"].astype(str)).any():
        raise ValueError("a row asserts that an identity recurs as itself")
