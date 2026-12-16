"""The W5 track-table schema, validated ON WRITE.

Same argument as :mod:`catalog.schema`, one workstream later: a product that
is wrong on disk has already been copied, cited and built on by the time
anybody reads it strictly.  What is new here is what has to be protected.

``primary``
    True for exactly ONE track set -- one (detector, rung, floor, rotation
    law, gap horizon, identity policy).  W5 produces eighteen, and seventeen
    of them exist so the eighteenth can be checked.  If "the tracks" could
    mean two things, every downstream number would be ambiguous and none would
    look it.

``role``
    ``product`` for the track set W5 delivers, ``sensitivity`` for the ladder
    and rotation-law and gap-horizon variants of it, ``diagnostic`` for the
    promoted-detector tracks.  The promoted catalogue is tracked to answer the
    fragmentation question (``docs/notes/fragmentation.md``), and
    ``preregistered.tracking`` names the BASELINE as what W5 tracks -- so a
    diagnostic row may never be marked primary, and :func:`validate` refuses a
    table where one is.

``policy``
    Must be present for both pre-registered policies wherever it is present
    for one.  Reporting Headline A under a single identity policy is the
    failure this schema exists to make impossible: hazard H3 says the policy
    can decide the answer, so the alternative has to be on disk beside it.

``detector``
    Checked against the cell.  A table claiming baseline tracks at an adaptive
    cell, or the reverse, is a mix-up that every later number would inherit
    silently -- the two catalogues differ by 40 points of completeness.
"""

from __future__ import annotations

from typing import Iterable

import pandas as pd

__all__ = ["KEY_COLUMNS", "validate", "stamp"]

#: The columns that identify WHICH track set a row belongs to.
KEY_COLUMNS: tuple[str, ...] = (
    "detector", "rung", "min_area_deg2", "eps_split",
    "rotation_law", "max_gap_frames", "policy", "role", "primary",
)

_ROLES = {"product", "sensitivity", "diagnostic"}


def stamp(df: pd.DataFrame, *, detector: str, rung: float,
          min_area_deg2: float, eps_split: str, rotation_law: str,
          max_gap_frames: int, policy: str, role: str,
          primary: bool) -> pd.DataFrame:
    """Attach the track-set key to every row of one run's output."""
    out = df.copy()
    out["detector"] = str(detector)
    out["rung"] = float(rung)
    out["min_area_deg2"] = float(min_area_deg2)
    out["eps_split"] = str(eps_split)
    out["rotation_law"] = str(rotation_law)
    out["max_gap_frames"] = int(max_gap_frames)
    out["policy"] = str(policy)
    out["role"] = str(role)
    out["primary"] = bool(primary)
    return out


def validate(df: pd.DataFrame, *, required: Iterable[str],
             primary_key: dict, licensed_cells: Iterable[tuple[float, float]],
             promoted_cells: Iterable[tuple[float, float]],
             policies: Iterable[str]) -> None:
    """Raise unless this is a track table the project will stand behind."""
    missing = [c for c in (*KEY_COLUMNS, *required) if c not in df.columns]
    if missing:
        raise ValueError(f"track table is missing columns: {missing}")
    if len(df) == 0:
        raise ValueError("track table is empty; a zero-row product is the W2 "
                         "section 8 failure mode, not a result")

    bad_role = set(df["role"].unique()) - _ROLES
    if bad_role:
        raise ValueError(f"unknown role(s) {sorted(bad_role)}; must be {_ROLES}")

    # A diagnostic may never be the product of record.  The promoted
    # catalogue is tracked to answer the fragmentation question, and
    # preregistered.tracking names the baseline as what W5 tracks.
    if bool((df["role"] == "diagnostic").any() and
            df.loc[df["role"] == "diagnostic", "primary"].any()):
        raise ValueError(
            "a diagnostic track set is marked primary.  preregistered."
            "tracking names the BASELINE catalogue as what W5 tracks; the "
            "promoted detector's tracks exist to answer the fragmentation "
            "question and may never stand in as the product.")

    # Exactly one primary track set, counting the policy: a result reported
    # under 'the primary' must mean one thing.
    prim = df.loc[df["primary"], list(KEY_COLUMNS[:-1])].drop_duplicates()
    if len(prim) != 1:
        raise ValueError(
            f"`primary` must select exactly one track set; it selects "
            f"{len(prim)}")
    p = prim.iloc[0]
    for k, want in primary_key.items():
        got = p[k]
        same = (float(got) == float(want) if isinstance(want, (int, float))
                and not isinstance(want, bool) else str(got) == str(want))
        if not same:
            raise ValueError(
                f"the primary track set has {k}={got!r}, but the "
                f"pre-registration says {want!r}")

    # Every cell must belong to the detector that claims it.
    lic = {(float(r), float(a)) for r, a in licensed_cells}
    promo = {(float(r), float(a)) for r, a in promoted_cells}
    for det, g in df.groupby("detector"):
        cells = {(float(r), float(a))
                 for r, a in zip(g["rung"], g["min_area_deg2"])}
        allowed = lic if det == "baseline" else promo
        unknown = cells - allowed
        if unknown:
            raise ValueError(
                f"detector {det!r} carries cells {sorted(unknown)} that its "
                f"own pre-registered ladder does not license")

    # Both identity policies must be present, or the sensitivity that hazard
    # H3 demands is not on disk.
    want_pol = set(policies)
    got_pol = set(df["policy"].unique())
    if not want_pol <= got_pol:
        raise ValueError(
            f"policies {sorted(want_pol - got_pol)} are missing.  Headline A "
            "must be quotable under both pre-registered identity policies; "
            "reporting one alone puts a free parameter under the headline.")

    if "lifetime_days" in df.columns and (df["lifetime_days"] < 0).any():
        raise ValueError("a track with negative lifetime")
    if "n_nodes" in df.columns and (df["n_nodes"] < 1).any():
        raise ValueError("a track with no detections in it")
