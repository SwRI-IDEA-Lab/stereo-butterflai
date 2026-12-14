"""The archive listing: fetch it, parse it, keep a snapshot of it.

Everything in W1 keys off this listing, so it is fetched once, written to disk
verbatim (gzipped) alongside the parsed table, and hashed into the manifest.
If the archive changes under us, the snapshot is what makes that visible rather
than merely confusing.

TWO THINGS THE LISTING DOES NOT GIVE YOU, both of which matter:

* **Sizes are rounded.**  Apache prints ``25M``, not a byte count.  So
  :func:`parse_index` records the string as ``listed_size`` and never pretends
  it is exact.  The exact check lives in the downloader, which compares the
  response's ``Content-Length`` against ``harvest.expected_bytes`` -- one
  2880-byte header block plus a 3601 x 1801 float32 image padded to a 2880
  multiple, 25 945 920 bytes.  Every file in the archive matches it.

* **The observation time is not in the listing either**, any more than it is in
  the FITS header (defect D2).  It is in the filename, and
  :func:`stereo_butterflai.io.naming.parse_frame_name` is the only thing
  allowed to read it.
"""

from __future__ import annotations

import datetime as dt
import gzip
import re
from pathlib import Path
from typing import Any

import pandas as pd

from ..config import load_config
from ..io import naming

__all__ = ["INDEX_ROW_RE", "fetch_index", "parse_index", "snapshot_index",
           "select_window", "assign_era", "load_index"]

#: One row of an Apache ``IndexOptions FancyIndexing`` table.  Deliberately
#: anchored on the frame-filename pattern: anything that is not a frame (the
#: parent-directory link, sibling products) simply does not match.
INDEX_ROW_RE = re.compile(
    r'<a href="(?P<name>\d{8}_\d{6}_\d{3}\.fts)">[^<]*</a>\s*</td>'
    r'\s*<td[^>]*>\s*(?P<modified>[\d-]+\s[\d:]+)\s*</td>'
    r'\s*<td[^>]*>\s*(?P<size>[^<\s]+)\s*</td>'
)


def fetch_index(url: str | None = None, *, timeout: int | None = None,
                user_agent: str | None = None) -> str:
    """GET the directory listing.  Returns the HTML as text.

    The ``User-Agent`` is a bare project name with no contact details: this is
    a public host and there is no reason to tell it who is asking.
    """
    import requests

    cfg = load_config()
    url = url or cfg.archive["fits_root"]
    r = requests.get(
        url,
        timeout=timeout or cfg.harvest["timeout_seconds"],
        headers={"User-Agent": user_agent or cfg.harvest["user_agent"]},
    )
    r.raise_for_status()
    return r.text


def parse_index(html: str, root: str | None = None) -> pd.DataFrame:
    """Parse a listing into one row per frame file.

    Columns: ``name``, ``url``, ``t_obs`` (UTC, FROM THE FILENAME), ``wavelength``,
    ``listed_size`` (the rounded string Apache prints), ``last_modified``
    (the archive's own timestamp -- the reprocessing BATCH, which is not the
    same thing as the header ``DATE`` card).

    Raises if the listing yields no frames: an empty parse is far more likely
    to be a changed page layout than an empty archive, and silently returning
    nothing would turn that into "the mirror is already complete".
    """
    root = root or load_config().archive["fits_root"]
    rows: list[dict[str, Any]] = []
    for m in INDEX_ROW_RE.finditer(html):
        name = m["name"]
        t_obs, wave = naming.parse_frame_name(name)
        rows.append({
            "name": name,
            "url": root.rstrip("/") + "/" + name,
            "t_obs": t_obs,
            "wavelength": wave,
            "listed_size": m["size"],
            "last_modified": m["modified"],
        })
    if not rows:
        raise ValueError(
            "no frame files parsed from the archive listing -- the page layout "
            "has probably changed; look at the snapshot before trusting anything"
        )
    df = pd.DataFrame(rows).sort_values("t_obs", ignore_index=True)
    df["t_obs"] = pd.to_datetime(df["t_obs"], utc=True)
    return df


def select_window(df: pd.DataFrame, start: dt.date, end: dt.date) -> pd.DataFrame:
    """Rows whose observation date falls in ``[start, end]``, inclusive."""
    d = df["t_obs"].dt.date
    return df[(d >= start) & (d <= end)].reset_index(drop=True)


def assign_era(t_obs: pd.Series) -> pd.Series:
    """Label each timestamp with its configured era, or ``unassigned``.

    ``unassigned`` is a real answer, not a failure: the harvest window is wider
    than the three named eras on purpose, so the frames between them (2010-08
    before ramp-in starts, 2014-10 to 2015-07 after science ends, 2016-01 after
    the two-observer era's PNG-derived end) get labelled honestly and counted
    in the W1 report rather than quietly forced into a neighbour.
    """
    cfg = load_config()
    d = pd.to_datetime(t_obs, utc=True).dt.date
    out = pd.Series(["unassigned"] * len(d), index=d.index, dtype=object)
    for name in ("science", "ramp_in", "two_observer"):
        era = cfg.era[name]
        out[(d >= era.start) & (d <= era.end)] = name
    return out


def snapshot_index(dest_dir: str | Path, html: str, df: pd.DataFrame) -> dict[str, Path]:
    """Write the verbatim listing (gzipped) and the parsed table side by side."""
    dest_dir = Path(dest_dir)
    dest_dir.mkdir(parents=True, exist_ok=True)
    raw = dest_dir / "archive_index_304fits.html.gz"
    tab = dest_dir / "archive_index_304fits.parquet"
    with gzip.open(raw, "wt", encoding="utf-8") as fh:
        fh.write(html)
    df.to_parquet(tab, index=False)
    return {"html": raw, "parquet": tab}


def load_index(dest_dir: str | Path) -> pd.DataFrame:
    """Read back a snapshotted index table."""
    return pd.read_parquet(Path(dest_dir) / "archive_index_304fits.parquet")
