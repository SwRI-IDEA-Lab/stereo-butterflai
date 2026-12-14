"""Per-frame quality control: the statistics, and the flags that make dirt loud.

Every check here exists because a specific defect in ``docs/known_dirt.md`` can
otherwise corrupt a result silently.  Nothing is ever dropped on a flag -- the
flag is recorded in the frame manifest and the W1 report counts them, so a
later workstream can decide.  Dropping frames here would hide the very thing
the flag was created to show.

THE CANONICAL QUIET-SUN REFERENCE IS THE WORKING-GRID MEDIAN.  It differs from
the native-grid median by about 0.7% (388.99 vs 391.77 DN/s on 2012-06-01),
which is scientifically immaterial and reproducibly fatal if left unpinned.
Detection runs on the working grid, so the reference is computed there; the
native value is recorded alongside as a cross-check and never used as a
threshold reference.
"""

from __future__ import annotations

import datetime as dt
from typing import Any

import numpy as np

from .. import grid, reduce as _reduce
from ..config import load_config
from ..io import fits_map, naming

__all__ = ["frame_stats", "qc_flags", "CONJUNCTION"]

#: The STEREO-A solar conjunction.  No FITS frame exists inside it at all (the
#: archive gap runs 2014-08-18 -> 2015-11-03), so this flag is expected never to
#: fire; it is kept because "expected never" is a claim the manifest should be
#: able to contradict.
CONJUNCTION = (dt.date(2015, 3, 19), dt.date(2015, 7, 14))


def frame_stats(native: np.ndarray, working: np.ndarray,
                coverage: np.ndarray) -> dict[str, Any]:
    """Every per-frame number the frame manifest carries.

    Computed once, here, because the alternative is re-reading 76 GB of native
    FITS in W3 to recover a median.
    """
    cfg = load_config()
    lat_limit = float(cfg.grid["analysis_lat_limit"])
    lat = grid.working_lat()
    band = np.abs(lat) <= lat_limit
    # D15: "no data" means NaN *or* below the floor.  Two of the 2928 frames
    # carry a missing observer written as near-zero noise, which every
    # NaN-based guard passes and which drags the quiet-Sun median down 25%.
    # Masking happens once, here, so no statistic below can forget it.
    floor = float(cfg.preregistered.low_signal_floor)
    inband = np.where(working[band, :] < floor, np.nan, working[band, :])
    return {
        "nan_frac": fits_map.nan_fraction(native),
        "nan_frac_working": fits_map.nan_fraction(working),
        "lon_gap_frac": fits_map.longitude_gap_fraction(native),
        # CANONICAL: the working-grid quiet-Sun median.  Every threshold in
        # this project is a multiple of this and of no other number (D4 / H2).
        "quiet_sun": float(np.nanmedian(inband)),
        "quiet_sun_native": float(fits_map.quiet_sun_level(native, lat_limit)),
        "p99": float(np.nanpercentile(inband, 99)),
        "low_signal_frac": fits_map.low_signal_fraction(native),
        "low_signal_wedge_deg": fits_map.low_signal_wedge_deg(native),
        "coverage_frac": float(coverage.mean() / (grid.BLOCK ** 2)),
        "native_shape": list(native.shape),
    }


def qc_flags(*, t_obs: dt.datetime, header: dict[str, Any], stats: dict[str, Any],
             era: str, local_bytes: int, duplicate: bool = False) -> list[str]:
    """Which QC flags this frame earns.  Drawn only from ``naming.QC_FLAGS``."""
    cfg = load_config()
    flags: list[str] = []

    if duplicate:                                                      # D2-adjacent
        flags.append("duplicate_timestamp")
    if naming.is_off_hour(t_obs) is False:
        # naming.is_off_hour returns True when the frame IS near a nominal slot.
        flags.append("off_hour")

    # D3: the DATE card is a bulk-reprocessing stamp, not an observation time.
    hdr_date = str(header.get("DATE", "")).strip()
    repro = cfg.archive["reprocessing_date"]
    repro = repro if isinstance(repro, dt.date) else dt.date.fromisoformat(str(repro))
    try:
        if hdr_date and dt.date.fromisoformat(hdr_date[:10]) >= repro:
            flags.append("post_reprocessing")
    except ValueError:
        pass

    if CONJUNCTION[0] <= t_obs.date() <= CONJUNCTION[1]:
        flags.append("conjunction_gap")

    expected_gap = cfg.era[era].longitude_gap if era in cfg.era else None
    if expected_gap is not None and stats["lon_gap_frac"] > expected_gap + 0.01:
        flags.append("partial_coverage")
    elif expected_gap is None and stats["lon_gap_frac"] > 0.01:
        flags.append("partial_coverage")

    if tuple(stats["native_shape"]) != (grid.NATIVE_NLAT, grid.NATIVE_NLON):
        flags.append("shape_mismatch")

    if local_bytes != int(cfg.harvest["expected_bytes"]):
        flags.append("byte_count_mismatch")

    # D15.  The threshold is structural, not tuned: over the whole harvest the
    # measured values are 124.8 deg, 102.8 deg and then 0.0 deg on every other
    # frame, so any cut between one pixel and 100 deg classifies identically.
    if stats.get("low_signal_wedge_deg", 0.0) >= 10.0:
        flags.append("low_signal_wedge")

    unknown = set(flags) - set(naming.QC_FLAGS)
    if unknown:                                                 # pragma: no cover
        raise AssertionError(f"invented QC flags: {sorted(unknown)}")
    return flags
