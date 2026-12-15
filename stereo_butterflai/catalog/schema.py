"""The W4 detection-table schema, validated ON WRITE.

Validating on read is the wrong end.  A catalogue that is wrong on disk has
already been copied, cited and tracked by the time anybody reads it strictly;
a catalogue that cannot be WRITTEN wrong never gets that far.

THE TWO COLUMNS THAT ARE NOT DESCRIPTIVE.

``licensed``
    W3b's gate passed in 5 of 6 cells.  1.6x / 4 deg2 failed at 1.60 sigma and
    is kept with ``licensed = False`` so the restriction stays visible in the
    product and auditable in W8 -- but no statistic may default to it.
    :func:`validate` refuses a table whose ``licensed`` flags disagree with
    the pre-registered ladder, so the restriction cannot be edited away by
    accident downstream.

``primary``
    True for exactly one (rung, floor, detector, epsilon split): the cell W5
    tracks.  :func:`validate` refuses a table where it is true for more than
    one combination, because "the catalogue" has to mean one thing.
"""

from __future__ import annotations

from typing import Iterable

import numpy as np
import pandas as pd

__all__ = ["COLUMNS", "DTYPES", "validate", "stamp"]

#: Required columns, in order.
COLUMNS: tuple[str, ...] = (
    # provenance of the detection
    "frame_index", "t_obs", "rotation",
    # which cell produced it, and whether that cell is licensed
    "rung", "min_area_deg2", "licensed", "detector", "eps_split", "primary",
    # where it is
    "lon", "lat", "lon_start", "lon_extent_deg", "lat_min", "lat_max",
    "straddles_seam",
    # how big and how bright
    "area_deg2", "n_pixels", "peak_contrast", "mean_contrast",
    # the geometry W6 and W9 need
    "mu_centroid", "winner_centroid", "mu_mean",
    # what the conditioning did to it
    "eps_extrapolated_frac", "coverage_frac",
)

DTYPES: dict[str, str] = {
    "frame_index": "int64", "rotation": "int64",
    "rung": "float64", "min_area_deg2": "float64",
    "licensed": "bool", "primary": "bool", "straddles_seam": "bool",
    # pandas reports a string column as "object" or "str" depending on its
    # version; both are strings and neither is a defect, so both are allowed.
    "detector": "str|object", "eps_split": "str|object",
    "lon": "float64", "lat": "float64", "area_deg2": "float64",
    "n_pixels": "int64", "winner_centroid": "uint8",
}


def stamp(df: pd.DataFrame, *, detector: str, eps_split: str,
          primary: dict, licensed_cells: Iterable[tuple[float, float]]
          ) -> pd.DataFrame:
    """Add ``detector``, ``eps_split``, ``licensed`` and ``primary``.

    ``licensed`` is recomputed from the pre-registered ladder rather than
    trusted from the shard, so the restriction has exactly one source.
    """
    lic = {(float(r), float(a)) for r, a in licensed_cells}
    out = df.copy()
    out["detector"] = str(detector)
    out["eps_split"] = str(eps_split)
    out["licensed"] = [(float(r), float(a)) in lic
                       for r, a in zip(out["rung"], out["min_area_deg2"])]
    out["primary"] = (
        (out["rung"] == float(primary["rung"]))
        & (out["min_area_deg2"] == float(primary["min_area_deg2"]))
        & (out["detector"] == str(primary["detector"]))
        & (out["eps_split"] == str(primary["eps_split"]))
    )
    return out


def validate(df: pd.DataFrame, *,
             licensed_cells: Iterable[tuple[float, float]],
             excluded_cells: Iterable[tuple[float, float]],
             primary: dict) -> None:
    """Raise if the table is not a catalogue this project will stand behind."""
    missing = [c for c in COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"catalogue is missing columns: {missing}")

    # Emptiness first: an empty frame's dtypes are whatever pandas defaulted
    # to, so a dtype complaint would bury the real fault.
    if len(df) == 0:
        raise ValueError("catalogue is empty; a zero-row product is the W2 "
                         "section 8 failure mode, not a result")

    for col, want in DTYPES.items():
        got = str(df[col].dtype)
        if got not in want.split("|"):
            raise ValueError(f"catalogue column {col!r} has dtype {got}, "
                             f"expected {want}")

    lic = {(float(r), float(a)) for r, a in licensed_cells}
    exc = {(float(r), float(a)) for r, a in excluded_cells}
    cells = {(float(r), float(a))
             for r, a in zip(df["rung"], df["min_area_deg2"])}
    unknown = cells - (lic | exc)
    if unknown:
        raise ValueError(f"catalogue contains cells that are neither licensed "
                         f"nor excluded: {sorted(unknown)}")

    # The restriction itself, enforced rather than described.
    for (r, a), g in df.groupby(["rung", "min_area_deg2"]):
        want = (float(r), float(a)) in lic
        if not bool(g["licensed"].all()) == want or g["licensed"].nunique() != 1:
            raise ValueError(
                f"cell {r}x/{a}deg2 is marked licensed={g['licensed'].iloc[0]} "
                f"but the pre-registered ladder says {want}")

    n_primary_cells = df.loc[df["primary"],
                             ["rung", "min_area_deg2", "detector",
                              "eps_split"]].drop_duplicates()
    if len(n_primary_cells) != 1:
        raise ValueError(
            f"`primary` must select exactly one (rung, floor, detector, "
            f"split); it selects {len(n_primary_cells)}")
    p = n_primary_cells.iloc[0]
    if (float(p["rung"]), float(p["min_area_deg2"])) not in lic:
        raise ValueError("the primary cell is not a licensed cell")
    if (float(p["rung"]) != float(primary["rung"])
            or float(p["min_area_deg2"]) != float(primary["min_area_deg2"])):
        raise ValueError("the primary cell is not the pre-registered one")

    # Longitudes are circular and must be in range; latitudes must be real.
    if not df["lon"].between(0.0, 360.0).all():
        raise ValueError("lon outside [0, 360]")
    if not df["lat"].between(-90.0, 90.0).all():
        raise ValueError("lat outside [-90, 90]")
    if not (df["area_deg2"] > 0).all():
        raise ValueError("a detected object with non-positive area")

    # Every object must clear its own cell's floor.  This is the check that
    # would catch a floor applied to the wrong column.
    below = df["area_deg2"] < df["min_area_deg2"] - 1e-9
    if below.any():
        raise ValueError(f"{int(below.sum())} objects fall below their own "
                         f"cell's area floor")
