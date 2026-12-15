"""Read the KMAS near-side sunspot reference.  READ-ONLY, ALWAYS.

The only external reference this project has.  Produced by the sibling repo
``sunspot-homogenization``; nothing here ever writes to it.

**What it can and cannot measure.**  KMAS tells us whether the detector found
a region that was *definitely there*.  That is **recall**.  It cannot measure
precision: EUV 304 A regions include spotless plage, so an EUV detection with
no KMAS group is **not** a false positive.  The ~4:1 EUV-to-sunspot excess is
the published behaviour of EUV region catalogues (SPoCA 190 EUV regions vs 37
NOAA; 51% of 6063 SMARP regions carry no NOAA number -- OUTLINE section 7),
not an error rate.  Reading it as one is the most inviting wrong conclusion
available in W4, which is why hard rule 8 exists.

**Defect D6 (the sibling repo's F2): ``group_id`` is reused for physically
distinct groups**, on 1.30% of group-days.  Nothing here keys on it.  The
benchmark matches on (epoch, lon, lat), so the defect cannot reach a recall
number; the id is carried through only as a label, and its repair belongs to
W6 where the recurrence linkage actually needs it.  ``tests/fixtures/
kmas_2012.csv`` carries the defect so a test can prove the immunity.

**Near-side-ness never comes from this file.**  KMAS's ``dist_center`` runs
0-177, which cannot be an on-disk angle, so its definition is unsettled and
W4 does not try to settle it.  Visibility comes from ``grid.L0`` and W2's
ephemeris (hard rule 11).  ``dist_center`` is carried unused, for W6.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

#: What the benchmark reads.  Everything else in the 34-column CSV is dropped
#: here rather than carried, so a later column rename cannot change a recall
#: number without this list failing first.
COLUMNS = ("t_obs", "lat", "lon", "area_corr", "group_id", "dist_center")

_NEEDED = ("year", "month", "day", "hour", "minute", "second",
           "latitude", "longitude", "area_corr", "group_id", "dist_center")


def sha256(path: str | Path) -> str:
    """The reference's hash, recorded as an input in the benchmark manifest."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _utc(t: pd.Timestamp | str) -> pd.Timestamp:
    """UTC, whether the caller passed a naive stamp, an aware one or a str."""
    ts = pd.Timestamp(t)
    return ts.tz_localize("UTC") if ts.tzinfo is None else ts.tz_convert("UTC")


def load(path: str | Path, *,
         t_start: pd.Timestamp | str | None = None,
         t_end: pd.Timestamp | str | None = None) -> pd.DataFrame:
    """The group-day table over a window, one row per group per observation.

    Rows with no latitude or longitude are **spotless days**: the survey
    recorded an observation and found nothing.  They are dropped here -- a
    spotless day contributes no group to recover -- but they are the reason
    the raw row count is far larger than the group-day count, so anything
    quoting a count must say which it means.
    """
    raw = pd.read_csv(path, usecols=list(_NEEDED), low_memory=False)

    # A group-day needs a position.  Without one there is nothing to match.
    have = raw["latitude"].notna() & raw["longitude"].notna()
    df = raw.loc[have].copy()

    df["t_obs"] = pd.to_datetime(
        dict(year=df["year"].astype(int), month=df["month"].astype(int),
             day=df["day"].astype(int), hour=df["hour"].astype(int),
             minute=df["minute"].astype(int),
             second=df["second"].astype(float).astype(int)),
        utc=True, errors="coerce")
    df = df.loc[df["t_obs"].notna()]

    if t_start is not None:
        df = df.loc[df["t_obs"] >= _utc(t_start)]
    if t_end is not None:
        df = df.loc[df["t_obs"] <= _utc(t_end)]

    out = pd.DataFrame({
        "t_obs": df["t_obs"].to_numpy(),
        "lat": df["latitude"].to_numpy(dtype=float),
        # Carrington already, and wrapped defensively: a 360.0 would fall
        # outside every bin edge and vanish without comment.
        "lon": np.mod(df["longitude"].to_numpy(dtype=float), 360.0),
        "area_corr": df["area_corr"].to_numpy(dtype=float),
        "group_id": df["group_id"].astype(str).to_numpy(),
        "dist_center": df["dist_center"].to_numpy(dtype=float),
    })
    return out.sort_values("t_obs").reset_index(drop=True)[list(COLUMNS)]


def describe(df: pd.DataFrame) -> dict[str, float]:
    """The counts the report quotes, computed once so both agree."""
    days = df["t_obs"].dt.floor("D")
    per_day = df.groupby(days).size()
    return {
        "group_days": int(len(df)),
        "unique_groups": int(df["group_id"].nunique()),
        "distinct_days": int(days.nunique()),
        "mean_groups_per_day": float(per_day.mean()),
        "median_groups_per_day": float(per_day.median()),
        "max_groups_per_day": int(per_day.max()),
        "lat_min": float(df["lat"].min()),
        "lat_max": float(df["lat"].max()),
        # D6 / F2, measured rather than cited.  A group_id that appears on
        # days far apart is the sibling repo's reuse defect; the benchmark
        # never keys on the id, so this is reported, not repaired (that is
        # W6's job).  Measured as the share of ids whose observations span
        # more than one solar rotation, which no single group does.
        "ids_spanning_over_a_rotation": int(_reused_ids(df)),
    }


def _reused_ids(df: pd.DataFrame, *, span_days: float = 27.2753) -> int:
    """How many group_ids cover a span no single sunspot group can live."""
    if df.empty:
        return 0
    span = df.groupby("group_id")["t_obs"].agg(lambda s: s.max() - s.min())
    return int((span > pd.Timedelta(days=span_days)).sum())
