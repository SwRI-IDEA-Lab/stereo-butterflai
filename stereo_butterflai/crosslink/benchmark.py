"""W4 stage 4: near-side RECALL against KMAS.  It selects nothing.

**Recall only.**  A KMAS sunspot group is a region that was definitely there.
Asking whether our detector found it is a fair question with a right answer.
The converse is not: an EUV 304 A detection with no KMAS group is spotless
plage, not a false positive, so **no precision number is computed here, and
none may be derived from these outputs.**  The EUV-to-sunspot ratio is
reported beside the published 2-5x precisely so the excess is read as the
known behaviour of EUV catalogues rather than as an error rate.

**It cannot move the operating point** (decision D4).  The primary cell was
pre-registered by gate margin before any recall number existed, and if recall
turns out low the primary does not move -- that is a measured property of the
catalogue for W9's selection function to carry.  Hard rule 8: cross-link and
score, never cut.

**Containment is measured against the label map, not a bounding box.**  The
match rule is "does the group fall inside the object's footprint" (OUTLINE
section 6(a)), and a bounding box is not a footprint -- using one would
inflate recall by exactly the amount the object is not rectangular.  So the
benchmark re-detects each frame and tests the group's pixel against the label
array.  That costs a second detection pass and buys the rule actually asked
for, plus an independent recomputation of the detector's own output.

**Recall is reported against emission angle to the WINNING observer.**  Not
against distance from the sub-Earth point.  A far-side object at STEREO-A
disk centre is seen under *better* geometry than a near-side object at
Earth's limb, and the near side rotates in Carrington longitude at exactly
the Carrington rate -- hazard H1's period -- so recall against longitude is
confounded by construction.  Both are written out so the confound is visible
in figure h08 rather than described.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from stereo_butterflai import grid

COLUMNS = (
    "frame_index", "t_obs", "dt_hours", "group_id", "lon", "lat",
    "area_corr", "mu_to_winner", "winner", "rung", "min_area_deg2",
    "licensed", "recovered", "object_area_deg2", "groups_in_object",
)


def assign_to_frames(kmas: pd.DataFrame, frames: pd.DataFrame, *,
                     window_h: float = 12.0) -> pd.DataFrame:
    """One group-day to its NEAREST frame, within the window.

    Nearest rather than all-within-window: at a 12 h cadence a +/-12 h window
    catches two frames, and counting the same group twice would weight it
    double in a recall denominator for no reason other than cadence.

    A group-day outside the window of every frame is dropped and counted --
    it is a day we cannot benchmark, which is a property of coverage, not a
    detection failure, and conflating the two is how recall gets understated.
    """
    ft = pd.Series(pd.to_datetime(frames["t_obs"], utc=True)).to_numpy()
    kt = pd.to_datetime(kmas["t_obs"], utc=True).to_numpy()
    order = np.argsort(ft)
    ft_sorted, idx_sorted = ft[order], np.asarray(frames.index)[order]

    pos = np.searchsorted(ft_sorted, kt)
    best = np.empty(len(kt), dtype=np.int64)
    dt = np.empty(len(kt), dtype=float)
    for i, p in enumerate(pos):
        cands = [c for c in (p - 1, p) if 0 <= c < len(ft_sorted)]
        deltas = [(abs((kt[i] - ft_sorted[c]) / np.timedelta64(1, "h")), c)
                  for c in cands]
        d, c = min(deltas)
        best[i], dt[i] = idx_sorted[c], (kt[i] - ft_sorted[c]) / np.timedelta64(1, "h")

    out = kmas.copy()
    out["frame_row"] = best
    out["dt_hours"] = dt
    keep = np.abs(out["dt_hours"]) <= window_h
    out.attrs["unbenchmarkable_group_days"] = int((~keep).sum())
    return out.loc[keep].reset_index(drop=True)


def recover(labels: np.ndarray, lon: np.ndarray, lat: np.ndarray
            ) -> tuple[np.ndarray, np.ndarray]:
    """Which groups land inside a labelled object, and which label.

    ``labels`` is the UNDOUBLED label array for one frame and one cell, 0
    where no object was detected.  Containment is membership, full stop: no
    radius, no nearest-object fallback, no second chance for a group that
    misses.  A fallback would quietly turn containment into proximity, which
    is the rule OUTLINE section 6(a) rejected.
    """
    lab = labels[grid.lat_index(lat), grid.lon_index(lon)]
    return lab != 0, lab


def summarise(df: pd.DataFrame, *, by: str, bins: np.ndarray) -> pd.DataFrame:
    """Recall in bins of one covariate, with the counts behind each point.

    The counts travel with the fraction because a recall of 1.00 from two
    groups and a recall of 1.00 from four hundred are not the same number,
    and a curve that shows only the fraction cannot be read safely.
    """
    b = pd.cut(df[by], bins=bins, include_lowest=True)
    g = df.groupby(b, observed=False)["recovered"]
    out = pd.DataFrame({"n": g.size(), "n_recovered": g.sum()})
    out["recall"] = out["n_recovered"] / out["n"].where(out["n"] > 0)
    # A binomial error bar, so a bin with three groups cannot masquerade as a
    # measurement.  Not a confidence interval: it is sqrt(p(1-p)/n).
    p = out["recall"]
    out["recall_err"] = np.sqrt(p * (1 - p) / out["n"].where(out["n"] > 0))
    return out.reset_index().rename(columns={by: "bin"})
