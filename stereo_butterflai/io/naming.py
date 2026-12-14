"""Frame filenames and the frame-manifest schema.

THE OBSERVATION TIME EXISTS ONLY IN THE FILENAME (defect D2).  The FITS primary
header carries no ``DATE-OBS``, no ``BUNIT``, no ephemeris; its ``DATE`` card is
the bulk-reprocessing date (``2016-01-26`` on pre-2016 files, defect D3), not an
observation time.  So :func:`parse_frame_name` is the single source of truth for
when a frame was taken, and anything that loses the filename loses the time.
"""

from __future__ import annotations

import datetime as dt
import re
from pathlib import Path

__all__ = [
    "FRAME_RE", "parse_frame_name", "format_frame_name",
    "QC_FLAGS", "FRAME_MANIFEST_COLUMNS", "is_off_hour",
]

FRAME_RE = re.compile(
    r"^(?P<ymd>\d{8})_(?P<hms>\d{6})_(?P<wave>\d{3})\.fts$"
)


def parse_frame_name(name: str | Path) -> tuple[dt.datetime, int]:
    """``"20120601_000615_304.fts"`` -> ``(datetime(2012,6,1,0,6,15), 304)``.

    Raises :class:`ValueError` on anything that does not match, rather than
    guessing -- a mis-parsed timestamp would silently corrupt every downstream
    cadence, drift rate and lifetime.
    """
    m = FRAME_RE.match(Path(name).name)
    if not m:
        raise ValueError(f"not a frame filename: {name!r}")
    t = dt.datetime.strptime(m["ymd"] + m["hms"], "%Y%m%d%H%M%S")
    return t.replace(tzinfo=dt.timezone.utc), int(m["wave"])


def format_frame_name(t: dt.datetime, wave: int = 304) -> str:
    """Inverse of :func:`parse_frame_name`."""
    return f"{t:%Y%m%d_%H%M%S}_{wave:03d}.fts"


def is_off_hour(t: dt.datetime, tolerance_min: int = 30) -> bool:
    """True if ``t`` is not near a nominal 00/12 UT slot.

    The nominal FITS cadence is 12 h, but the archive's actual timestamps carry
    the compositing minute (e.g. 00:06:15), and the PNG index confirmed genuine
    off-hour frames exist.  Flag them; do not drop them here.
    """
    for slot in (0, 12):
        delta = abs((t.hour - slot) * 60 + t.minute)
        if min(delta, 24 * 60 - delta) <= tolerance_min:
            return True
    return False


#: Fixed QC vocabulary.  W1 populates these; it does not invent new ones.
QC_FLAGS = (
    "duplicate_timestamp",   # another frame carries the same t_obs
    "off_hour",              # not near a nominal 00/12 UT slot
    "post_reprocessing",     # header DATE >= archive.reprocessing_date
    "conjunction_gap",       # inside the 2015-03..2015-07 STEREO-A conjunction
    "partial_coverage",      # lon_gap_frac above the era's expectation
    "shape_mismatch",        # NAXIS not 3601 x 1801
)

#: Columns of the per-frame manifest table (parquet), populated in W1.
FRAME_MANIFEST_COLUMNS = (
    "path",            # local path, relative to paths.raw_fits
    "url",             # source URL
    "t_obs",           # datetime64[ns, UTC]  -- FROM THE FILENAME ONLY (D2)
    "wavelength",      # int
    "bytes",           # int
    "sha256",          # str
    "header_date",     # str, the DATE card (reprocessing date, not obs time)
    "nan_frac",        # float, fraction of the map that is NaN
    "lon_gap_frac",    # float, fraction of Carrington longitude with no data
                       #        within |lat| < grid.analysis_lat_limit
    "qc_flags",        # list[str], drawn from QC_FLAGS
)
