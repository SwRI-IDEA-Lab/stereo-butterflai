"""Parquet tables with a schema check.

Tables are the catalogue's currency (W7) and the lineage's on-disk form (W5).
Reading one without checking its columns is how a renamed field becomes a
silent NaN column three workstreams later.
"""

from __future__ import annotations

from pathlib import Path
from typing import Iterable

import pandas as pd

__all__ = ["write_table", "read_table", "check_columns"]


def check_columns(df: pd.DataFrame, required: Iterable[str], *, name: str = "table") -> None:
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"{name} is missing required columns: {missing}")


def write_table(df: pd.DataFrame, path: str | Path, *,
                required: Iterable[str] | None = None) -> Path:
    if required is not None:
        check_columns(df, required, name=str(path))
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(path, index=False)
    return path


def read_table(path: str | Path, *, required: Iterable[str] | None = None) -> pd.DataFrame:
    df = pd.read_parquet(path)
    if required is not None:
        check_columns(df, required, name=str(path))
    return df
