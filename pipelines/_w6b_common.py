"""Shared paths and set selection for the splitting-signal diagnostic.

**Outside the hashed stage chain**, like ``probe_fragmentation.py`` and
``measure_clv_by_brightness.py``.  There is deliberately **no work hash and
no ledger key here**: the probe registers nothing, so adding an arm to it
must not be able to declare a single W4 shard, W5 track or W6 link stale.
That is hard rule 12 read the other way round -- a stage keys on what it
reads, and a stage that nothing reads keys on nothing.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai.config import load_config                        # noqa: E402

from _w5_common import set_tag, track_sets                              # noqa: E402

__all__ = ["PREFIX", "probe_dir", "png_dir", "pairs_path", "controls_path",
           "temporal_path", "kinematic_path", "channels_path",
           "png_gate_path", "events_path", "summary_path",
           "probe_sets", "tag_of", "png_channels", "png_channel_mk",
           "PNG_FAMILY", "APERTURE_DEG", "SEED_MIN_SEP_DEG"]

PREFIX = "w6b"

#: The aperture radius for Arm B, in degrees.  About 2-3 working cells: wide
#: enough that a centroid error of one cell does not empty it, narrow enough
#: that two groups 10 deg apart do not share pixels.  Reported, not tuned --
#: the probe runs a second radius as a robustness column.
APERTURE_DEG = 1.0

#: Below this separation two groups are not resolvable as separate apertures
#: at 0.4 deg/px and the pair is reported but flagged, never silently dropped.
SEED_MIN_SEP_DEG = 2.0

#: Cool -> hot.  304 is included because it is the GATE: the channel that has
#: both a PNG and a FITS, and so the only one that can show whether the PNG
#: path reproduces the calibrated answer at all.
#:
#: **171 IS NOT HERE, AND THE PI ASKED FOR IT.**  The synchronic PNG product
#: at ``EUV_synchronic/euvi_aia/`` serves exactly three channels -- 195, 284
#: and 304, in two families (``euvi_aia`` with SDO, ``euvi_only`` without).
#: ``euvi_aia/171/`` returns 404 and the product index lists no 171 anywhere.
#: An earlier note in this session said the page named 304/171/195/284; that
#: was wrong, and the decision to add 171 rested on it.  The temperature
#: sequence is therefore 0.08 MK (304), 1.4 MK (195), 1.8 MK (284): two
#: coronal points rather than three, and no 1.0 MK rung between the
#: chromosphere and the corona.
png_channels = (304, 195, 284)

#: Approximate formation temperature, in MK.  Reported with every per-channel
#: number so the sequence is read as a sequence.
png_channel_mk = {304: 0.08, 195: 1.4, 284: 1.8}

#: The PNG family.  ``euvi_aia`` includes SDO/AIA and so has no longitude
#: gap, which is the whole premise of this project; ``euvi_only`` is the
#: two-spacecraft composite and is NOT used.
PNG_FAMILY = "euvi_aia"


def probe_dir() -> Path:
    d = load_config().path("data_root") / "probe_splitting"
    d.mkdir(parents=True, exist_ok=True)
    return d


def png_dir() -> Path:
    d = load_config().path("data_root") / "raw" / "png_series"
    return d


def pairs_path() -> Path:
    return probe_dir() / "pairs_spatial.parquet"


def controls_path() -> Path:
    return probe_dir() / "pairs_controls.parquet"


def temporal_path() -> Path:
    return probe_dir() / "pairs_temporal.parquet"


def kinematic_path() -> Path:
    return probe_dir() / "pairs_kinematic.parquet"


def events_path() -> Path:
    return probe_dir() / "png_events.parquet"


def channels_path() -> Path:
    return probe_dir() / "pairs_channels.parquet"


def png_gate_path() -> Path:
    return probe_dir() / "png_fits_gate.parquet"


def summary_path() -> Path:
    return probe_dir() / "signal_summary.parquet"


def probe_sets() -> list[dict]:
    """The product set, and the promoted set as the comparison arm.

    Two, not eighteen.  The 18 track sets are overlapping views of the same
    Sun -- the duplication that inflated W6's recurrence headline from 5 pairs
    to 131 rows -- so running every one would multiply rows without adding
    information.  The promoted (``adaptive``) set earns its place for a
    specific reason: it is a detector that has **already** split these
    envelopes (W5 section 9: 72.17% of blended baseline objects resolve into
    >= 2 promoted tracks), so it acts as a partial answer key.  A signal that
    is strong in baseline blends and absent in promoted ones is measuring the
    split and not noise.
    """
    sets = track_sets()
    product = [t for t in sets if t["primary"]]
    if not product:
        raise RuntimeError("no primary track set; _w5_common.track_sets() "
                           "must name exactly one")
    prod = product[0]
    other = "adaptive" if prod["detector"] == "baseline" else "baseline"
    comp = [t for t in sets
            if t["detector"] == other
            and t["rotation_law"] == prod["rotation_law"]
            and t["max_gap_frames"] == prod["max_gap_frames"]]
    # The promoted PRIMARY cell, which is the one W4's gate promoted.
    from _w4_common import primary_for
    pf = primary_for(other)
    pick = [t for t in comp
            if t["rung"] == float(pf["rung"])
            and t["min_area_deg2"] == float(pf["min_area_deg2"])]
    out = [dict(prod, arm="product")]
    if pick:
        out.append(dict(pick[0], arm="comparison"))
    return out


def tag_of(ts: dict) -> str:
    return set_tag(ts)
