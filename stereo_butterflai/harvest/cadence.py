"""The observing record: which 12-hour slots exist, and which do not.

OUTLINE section 0 is emphatic that an observing record must exist BEFORE any
rate is computed, and W9's null has to preserve the observing cadence.  Neither
is served by inferring the cadence from which rows happen to be in the frame
manifest, so the slot grid is a table somebody can read.

What it makes visible, measured on the live listing for the harvest window:
2928 frames over 2010-08-01 -> 2016-01-31; 1516 of 2010 days present; 1412 days
with the nominal two frames and 104 with only one; 30 gaps longer than a day,
the largest being 2014-08-18 -> 2015-11-03 (442 days), which is what truncates
the science era to 2014-08-18 (defect D13).
"""

from __future__ import annotations

import datetime as dt

import numpy as np
import pandas as pd

from ..config import load_config

__all__ = ["slot_grid", "match_slots", "gap_runs"]


def slot_grid(start: dt.date, end: dt.date, cadence_hours: int | None = None
              ) -> pd.DatetimeIndex:
    """Every nominal observing slot in ``[start, end]``, inclusive of both days.

    The nominal grid is 00 and 12 UT.  The archive's actual timestamps carry a
    compositing minute (``:06`` and ``:16`` are the two families in this
    window), so a frame is matched to the nearest slot rather than required to
    sit on it.
    """
    cadence_hours = cadence_hours or int(load_config().archive["cadence_hours"])
    t0 = dt.datetime.combine(start, dt.time(0), tzinfo=dt.timezone.utc)
    t1 = dt.datetime.combine(end, dt.time(23, 59, 59), tzinfo=dt.timezone.utc)
    return pd.date_range(t0, t1, freq=f"{cadence_hours}h", tz="UTC")


def match_slots(frames: pd.DataFrame, start: dt.date, end: dt.date, *,
                tolerance_min: float = 180.0,
                cadence_hours: int | None = None) -> pd.DataFrame:
    """One row per nominal slot: which frame filled it, or none.

    Columns: ``slot``, ``present``, ``name``, ``t_obs``, ``offset_min``
    (observed minus nominal), ``era``.

    A frame further than ``tolerance_min`` from every slot leaves its nearest
    slot empty and is still in the frame manifest -- the slot table describes
    the cadence, not the catalogue, and the two are allowed to disagree as long
    as the disagreement is visible.
    """
    from .index import assign_era

    slots = slot_grid(start, end, cadence_hours)
    out = pd.DataFrame({
        "slot": slots,
        "present": False,
        "name": pd.Series([None] * len(slots), dtype=object),
        "t_obs": pd.Series(pd.NaT, index=range(len(slots)), dtype="datetime64[ns, UTC]"),
        "offset_min": np.nan,
    })

    if len(frames):
        f = frames.sort_values("t_obs").reset_index(drop=True)
        t = pd.to_datetime(f["t_obs"], utc=True)
        sv = slots.tz_convert(None).to_numpy().astype("datetime64[ns]")
        tv = t.dt.tz_convert(None).to_numpy().astype("datetime64[ns]")
        right = np.searchsorted(sv, tv)
        left = np.clip(right - 1, 0, len(sv) - 1)
        right = np.clip(right, 0, len(sv) - 1)
        dl = np.abs((tv - sv[left]).astype("timedelta64[s]").astype(float))
        dr = np.abs((tv - sv[right]).astype("timedelta64[s]").astype(float))
        near = np.where(dl <= dr, left, right)
        off_s = (tv - sv[near]).astype("timedelta64[s]").astype(float)

        cand = pd.DataFrame({
            "slot_i": near,
            "row": np.arange(len(f)),
            "offset_min": off_s / 60.0,
        })
        cand = cand[np.abs(cand["offset_min"]) <= tolerance_min]
        # One frame per slot: if two land on the same slot, the closer wins and
        # the other is left out of the cadence table (it stays in the frame
        # manifest, flagged duplicate_timestamp).
        cand = (cand.assign(absoff=cand["offset_min"].abs())
                    .sort_values("absoff")
                    .drop_duplicates("slot_i", keep="first"))

        si = cand["slot_i"].to_numpy()
        ri = cand["row"].to_numpy()
        out.loc[si, "present"] = True
        out.loc[si, "name"] = f["name"].to_numpy()[ri]
        out.loc[si, "t_obs"] = t.iloc[ri].to_numpy()
        out.loc[si, "offset_min"] = np.round(cand["offset_min"].to_numpy(), 2)

    out["era"] = assign_era(out["slot"])
    return out


def gap_runs(slots: pd.DataFrame, min_days: float = 1.0) -> pd.DataFrame:
    """Contiguous runs of missing slots, longest first."""
    miss = ~slots["present"].to_numpy()
    runs = []
    i = 0
    while i < len(miss):
        if miss[i]:
            j = i
            while j + 1 < len(miss) and miss[j + 1]:
                j += 1
            span_h = (slots["slot"].iloc[j] - slots["slot"].iloc[i]).total_seconds() / 3600
            runs.append({
                "start": slots["slot"].iloc[i],
                "end": slots["slot"].iloc[j],
                "n_slots": j - i + 1,
                "days": round(span_h / 24 + 0.5, 2),
            })
            i = j + 1
        else:
            i += 1
    df = pd.DataFrame(runs)
    if len(df):
        df = df[df["days"] >= min_days].sort_values("days", ascending=False,
                                                    ignore_index=True)
    return df
