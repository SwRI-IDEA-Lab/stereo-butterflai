"""W6 stage 1: make the KMAS reference able to carry IDENTITY.

W4 asked KMAS one question -- "was a region that was definitely there found?"
-- and for that question the reference needed no repair: the benchmark matched
on (epoch, lon, lat) and never touched ``group_id``, so the sibling repo's
defect D6 could not reach a recall number.

W6 asks a different question.  The recurrence linkage table asserts that two
KMAS groups *are the same physical region*, and the thing being asserted about
is the identifier.  Two properties the reference does not have must therefore
be built first, and both are listed in OUTLINE section 0 as "check before W6
leans on it".

**1.  A no-group day is not the same as a day with no observation (D29).**
KMAS carries a row for every calendar day -- all 26 663 of them from 1954 to
2026 -- and writes a day with no groups as a single row of literal ZEROS:
``latitude 0.0``, ``longitude 0.0``, ``area_obs 0.0``, a null ``group_id`` and
a timestamp of exactly ``00:00:00``.  Latitude 0, longitude 0 is a perfectly
valid heliographic coordinate, so a NaN test passes it, and
:func:`kmas_reference.load` did pass it: **131 phantom group-days entered W4's
recall denominator in the science window, all at Carrington longitude 0** --
a Carrington-FIXED point, in a project whose headline is active longitudes.

That is defect **D15's exact shape in a different file**: no data written as a
finite, plausible value instead of NaN, with every guard reporting success.
The marker is separable on four fields at once, which is why it is safe to key
on: in the science window no real group-day has a timestamp of 00:00:00 (real
Kislovodsk observations run 02:52-10:00 UT), and no real group-day sits at
exactly (0.0, 0.0) with zero area and no id.

Whether such a day is *observed and spotless* or *not observed at all* the file
does not say -- but it can be measured rather than assumed, and
:func:`classify_no_group_days` does: a day flanked by groups on both sides
cannot have been spotless, because a sunspot group lives days to weeks.

**2.  Defect D6: a ``group_id`` reused for physically distinct groups.**
The repair reads KMAS TIMESTAMPS ONLY.  EUV continuity is the *evidence* for a
recurrence assertion, so it may not also be what decided which ids to split --
that would make the product circular, and
``preregistered.crosslink.kmas_id_repair.uses_euv`` is validated false.

The gap constant is a structural separator rather than a tuned cut, in the
same sense as ``low_signal_floor``: measured over the science window, the
largest gap inside a continuous observation run is **8.00 d** and the smallest
gap that is id reuse is **309.01 d**, so any value in that 301-day empty band
is the same classifier.  :func:`gap_separation` re-measures it so a future
KMAS release that narrows the band fails a check instead of passing quietly.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

__all__ = ["NO_GROUP_COLUMNS", "UID_COLUMNS", "OBSERVING_DAY_COLUMNS",
           "mark_no_group_rows", "observing_days", "classify_no_group_days",
           "gap_separation", "repair_ids"]

#: Columns :func:`mark_no_group_rows` adds.
NO_GROUP_COLUMNS = ("is_no_group_marker",)

#: Columns :func:`repair_ids` adds.
UID_COLUMNS = ("kmas_uid", "id_reused", "uid_run")

#: The observing-day record's schema.
OBSERVING_DAY_COLUMNS = ("day", "n_groups", "has_groups", "no_group_marker",
                         "neighbour_groups_before", "neighbour_groups_after",
                         "verdict")


def mark_no_group_rows(df: pd.DataFrame, *, spec: dict) -> pd.DataFrame:
    """Flag the zero rows KMAS writes for a day with no groups (D29).

    ``spec`` is ``preregistered.crosslink.observing_days``.  **All** of its
    ``marker_fields`` must hold, together with the marker timestamp: any one
    of them alone could be a real measurement.  A group genuinely at latitude
    0 is ordinary; a group at latitude 0 *and* longitude 0 *and* zero area
    *and* no identifier *and* a timestamp of midnight is a filler row.

    Returns a copy with ``is_no_group_marker``.  Nothing is dropped here --
    the caller decides, and the count is reported either way.
    """
    out = df.copy()
    fields = set(spec["marker_fields"])
    hhmmss = str(spec["marker_time_utc"])

    cond = pd.Series(True, index=out.index)
    if "lat_eq_0" in fields:
        cond &= out["lat"].to_numpy() == 0.0
    if "lon_eq_0" in fields:
        cond &= out["lon"].to_numpy() == 0.0
    if "area_eq_0" in fields:
        cond &= out["area_corr"].to_numpy() == 0.0
    if "null_group_id" in fields:
        gid = out["group_id"]
        # ``kmas_reference.load`` casts to str, so a null id can arrive as a
        # pandas NA or as the string 'nan'.  Both are the same absence.
        cond &= (gid.isna().to_numpy()
                 | (gid.astype("string").fillna("nan").str.lower()
                    .isin(["nan", "none", "<na>", ""]).to_numpy()))
    cond &= (pd.to_datetime(out["t_obs"], utc=True).dt.strftime("%H:%M:%S")
             == hhmmss).to_numpy()

    out["is_no_group_marker"] = cond.to_numpy()
    return out


def observing_days(df: pd.DataFrame) -> pd.DataFrame:
    """One row per calendar day: did KMAS see anything, and was it flagged.

    ``df`` must already carry ``is_no_group_marker``.  The output is the
    exposure record OUTLINE section 0 asks for: without it an absent group is
    indistinguishable from weather, and every recurrence gap is mis-measured.
    """
    d = df.copy()
    d["day"] = pd.to_datetime(d["t_obs"], utc=True).dt.floor("D")
    real = d.loc[~d["is_no_group_marker"]]
    per = real.groupby("day").size()
    marker = d.groupby("day")["is_no_group_marker"].any()

    days = pd.DataFrame({"day": marker.index})
    days["n_groups"] = days["day"].map(per).fillna(0).astype(int)
    days["has_groups"] = days["n_groups"] > 0
    days["no_group_marker"] = days["day"].map(marker).to_numpy()
    return days.sort_values("day").reset_index(drop=True)


def classify_no_group_days(days: pd.DataFrame) -> pd.DataFrame:
    """Was a no-group day spotless, or simply not observed?  Measure it.

    The file does not say, so the question is answered from the Sun rather
    than from the file: **a sunspot group lives days to weeks**, so a day
    flanked by groups on both sides cannot have been spotless.  A day whose
    neighbours are also empty is genuinely ambiguous and is labelled so --
    though a run of consecutive empty days is itself more consistent with a
    weather spell than with the Sun clearing and re-spotting.

    ``verdict`` is one of ``observed``, ``not_observed`` (neighbours on both
    sides carry groups) or ``ambiguous``.  It is a REPORTED classification,
    never a cut: no row is removed on the strength of it.
    """
    out = days.sort_values("day").reset_index(drop=True).copy()
    n = out["n_groups"].to_numpy()
    before = np.concatenate([[0], n[:-1]])
    after = np.concatenate([n[1:], [0]])
    # Only meaningful where the neighbour is the adjacent calendar day.
    day = out["day"].to_numpy()
    one = np.timedelta64(1, "D")
    adj_before = np.concatenate([[False], (day[1:] - day[:-1]) == one])
    adj_after = np.concatenate([(day[1:] - day[:-1]) == one, [False]])
    before = np.where(adj_before, before, -1)
    after = np.where(adj_after, after, -1)

    out["neighbour_groups_before"] = before
    out["neighbour_groups_after"] = after
    flanked = (before > 0) & (after > 0)
    verdict = np.where(out["has_groups"].to_numpy(), "observed",
                       np.where(flanked, "not_observed", "ambiguous"))
    out["verdict"] = verdict
    return out[list(OBSERVING_DAY_COLUMNS)]


def gap_separation(df: pd.DataFrame) -> dict[str, float]:
    """Re-measure the empty band the D6 repair constant sits in.

    Returns the largest gap inside a continuous observation run (below one
    rotation) and the smallest gap above it.  The constant is only a
    structural separator while that band stays wide; if a future KMAS release
    narrows it, this is what fails a check instead of the repair quietly
    changing meaning.
    """
    d = df.loc[~df.get("is_no_group_marker", False)].sort_values(
        ["group_id", "t_obs"])
    gaps = (d.groupby("group_id")["t_obs"].diff()
            .dt.total_seconds().to_numpy() / 86400.0)
    gaps = gaps[np.isfinite(gaps)]
    if gaps.size == 0:
        return {"n_gaps": 0.0, "largest_run_gap_days": float("nan"),
                "smallest_reuse_gap_days": float("nan"),
                "band_width_days": float("nan")}
    rot = 27.2753
    inside = gaps[gaps <= rot]
    above = gaps[gaps > rot]
    lo = float(inside.max()) if inside.size else 0.0
    hi = float(above.min()) if above.size else float("inf")
    return {"n_gaps": float(gaps.size), "largest_run_gap_days": lo,
            "smallest_reuse_gap_days": hi, "band_width_days": hi - lo}


def repair_ids(df: pd.DataFrame, *, max_gap_days: float) -> pd.DataFrame:
    """Split a reused ``group_id`` into ``kmas_uid``s, on KMAS time alone.

    A run is broken wherever one id's consecutive observations are further
    apart than ``max_gap_days``.  ``kmas_uid`` is ``<group_id>#<run>`` with the
    run number appended ONLY where the id was actually split, so an unaffected
    id keeps a readable name and a reader can see at a glance which ids the
    repair touched.

    ``id_reused`` marks every row of an id that was split -- including its
    first run.  That is deliberate: the defect is a property of the
    IDENTIFIER, not of one of its halves, and the recurrence table is reported
    both with and without those ids.

    **No EUV input, by construction.**  Nothing in this function sees a track,
    a detection or a label.
    """
    d = df.sort_values(["group_id", "t_obs"]).copy()
    gaps = (d.groupby("group_id")["t_obs"].diff()
            .dt.total_seconds() / 86400.0)
    brk = (gaps > float(max_gap_days)).fillna(False)
    d["uid_run"] = brk.groupby(d["group_id"]).cumsum().astype(int)

    n_runs = d.groupby("group_id")["uid_run"].transform("max")
    d["id_reused"] = (n_runs > 0).to_numpy()
    d["kmas_uid"] = np.where(
        d["id_reused"].to_numpy(),
        d["group_id"].astype(str) + "#" + d["uid_run"].astype(str),
        d["group_id"].astype(str))
    return d.sort_values("t_obs").reset_index(drop=True)
