"""Per-frame detection QC, and the one-observer wedge mask.

NOTHING HERE IS A CUT.  A frame outside the envelope is FLAGGED and kept, the
way W1 flags the three one-observer frames and W3 kept them.  The point is that
a frame which detects 300 objects or 1 is visible in the catalogue rather than
averaged into a longitude statistic.

THE WEDGE MASK IS NOT OPTIONAL, AND THAT IS A MEASUREMENT.  On the three
one-observer frames (defects D14, D15) a wedge of longitude was imaged by
nobody.  Most of it is already NaN in the conditioned cube, because
``_mask_low`` removes both the honest NaN and the near-zero finite noise the
compositor wrote instead.  But not all of it: measured on the parity cube,

    2011-10-27  missing Earth      149 deg wedge   22.8% still FINITE
    2012-03-25  missing STEREO-B   131 deg wedge    4.0% still FINITE
    2013-03-11  missing Earth      138 deg wedge    3.1% still FINITE

Those finite pixels sit where no observer was looking, and a detector run on
them would find objects in a region nobody imaged.  Each frame is masked with
its OWN measured limb cutoff -- 58.0, 63.5 and 69.5 degrees -- because W2
section 5 proved there is no single cutoff.
"""

from __future__ import annotations

from typing import Any, Mapping, Sequence

import numpy as np

from .. import grid

__all__ = ["wedge_mask", "apply_wedge", "frame_qc", "QC_FLAGS"]

QC_FLAGS = ("too_few_objects", "too_many_objects", "one_object_dominates",
            "wedge_masked")


def wedge_mask(states: Mapping[str, Sequence[float]], *, missing: str,
               cutoff_deg: float, lat_limit: float = 60.0) -> np.ndarray:
    """``(nlat, nlon)`` boolean: True where no REMAINING observer was looking.

    Delegates the column selection to ``geometry.seams.predicted_unobserved``,
    which is the W2 measurement, rather than re-deriving a horizon here.
    """
    from ..geometry.seams import predicted_unobserved

    cols = predicted_unobserved(states, missing=missing,
                                cutoff_deg=float(cutoff_deg),
                                lat_limit=lat_limit)
    return np.broadcast_to(cols[None, :],
                           (grid.WORKING_NLAT, grid.WORKING_NLON)).copy()


def apply_wedge(field: np.ndarray, mask: np.ndarray) -> tuple[np.ndarray, int]:
    """Set the unobserved wedge to NaN.  Returns ``(field, n_finite_removed)``.

    The count is returned rather than discarded because it is the measurement
    that justifies the mask: if it were always zero the mask would be dead
    code, and on one of the three frames it is 22.8% of the wedge.
    """
    out = np.asarray(field, dtype="float64").copy()
    killed = int(np.sum(np.isfinite(out) & mask))
    out[mask] = np.nan
    return out, killed


def frame_qc(areas: Sequence[float], cfg_qc: Mapping[str, Any], *,
             wedge_masked: bool = False) -> list[str]:
    """Flags for one frame at one ladder cell.  Never a reason to drop it."""
    flags: list[str] = []
    n = len(areas)
    if n < int(cfg_qc["min_objects_per_frame"]):
        flags.append("too_few_objects")
    if n > int(cfg_qc["max_objects_per_frame"]):
        flags.append("too_many_objects")
    if n:
        total = float(np.sum(areas))
        if total > 0 and float(np.max(areas)) / total > float(
                cfg_qc["max_largest_object_fraction"]):
            flags.append("one_object_dominates")
    if wedge_masked:
        flags.append("wedge_masked")
    return flags
