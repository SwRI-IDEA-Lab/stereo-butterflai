"""Earth-blind passages: the denominator Headline A never had.

WHY THIS MODULE EXISTS
----------------------
``preregistered.tracker.survival_definition`` is vacuous (defect D26).
``survived_transit`` is ``n_far_side_transits > 0``, and ``_transits`` counts
far-side runs **with a near-side node on both sides inside one track** -- so a
transit cannot exist unless identity already carried across it.  The column
reads 1.0000 under both policies and no data could move it.

**The numerator was never the problem.**  The denominator counted only the
passages where the answer was already yes.  This module builds the other
denominator: every passage a region *entered*, whatever became of it.

THE CROSSING IS GEOMETRY, NOT A DETECTION
-----------------------------------------
That distinction is the whole construction, so it is worth stating flatly.

A crossing here is **not** "an edge that leads from a near-side node to a
far-side node".  That would be an observation about the tracker, and it would
re-create D26 one layer down: a region whose identity is lost exactly at the
terminator would contribute no crossing, exactly as it contributes no transit.

A crossing is instead a fact about **a longitude and a clock**.  The Sun
turns; ``L0`` advances; a Carrington longitude that was Earth-visible at
``pos`` is Earth-invisible at ``pos + 1``.  That happens whether or not the
detector finds anything there, so every region present at the last Earth-
visible epoch of its own longitude enters the denominator -- including the
ones that are never seen again.

THE FAR SIDE IS OBSERVED, WHICH IS WHY ANY OF THIS IS POSSIBLE
--------------------------------------------------------------
STEREO-A + STEREO-B + SDO image the whole Sun every 12 h with no longitude
gap.  "Far side" is a label on a longitude **relative to Earth**, not a place
this detector cannot see.  The failures are not unobservable; they were never
counted.

L0 COMES IN AS AN ARGUMENT, DELIBERATELY
----------------------------------------
``l0_deg`` is required rather than computed here, for the same reason
``tracks.summarise`` requires it: there is then no path by which
``grid.L0_closed_form`` could sneak in.  Its error is a ~1.4 deg **annual**
oscillation (defect D9, hard rule 11), and an annual systematic in longitude
is precisely what this project cannot absorb.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .. import grid
from . import rotation

__all__ = ["near_side", "CROSSING_COLUMNS", "find_crossings"]

#: One row per qualifying Earth-blind passage.  ``*_qualify`` columns record
#: what was known BEFORE the crossing and nothing else -- see
#: ``preregistered.survival.qualifier.may_use_post_crossing_information``.
CROSSING_COLUMNS = (
    "crossing_id", "policy", "set_tag",
    "pos", "label", "frame_index", "lon", "lat", "area_deg2",
    "track_id", "n_nodes_before", "area_at_crossing",
    "return_pos", "return_pos_lo", "return_pos_hi",
    "blind_days", "lon_predicted_at_return",
    "returns_within_series", "crossing_on_wedge_frame",
    "max_cadence_gap_days", "blind_interval_complete",
)


def near_side(lon_deg, l0_deg, half_angle_deg: float) -> np.ndarray:
    """``|lon - L0| <= half_angle``, wrapped.  The W4/W5/W6 definition.

    ``grid.lon_delta`` rather than a plain subtraction, so a region at
    Carrington 359 and an ``L0`` of 2 are 3 deg apart and not 357 (defect
    D12's axis).
    """
    return np.abs(grid.lon_delta(lon_deg, l0_deg)) <= float(half_angle_deg)


def find_crossings(nodes: pd.DataFrame, *, l0_deg: np.ndarray,
                   t_days: np.ndarray, policy: str,
                   half_angle_deg: float = 90.0,
                   law: str | None = None,
                   min_blind_days: float = 5.0,
                   return_tolerance_days: float = 2.0,
                   area_min_deg2: float = 0.0,
                   min_nodes_before: int = 1,
                   max_scan_positions: int = 120,
                   wedge_pos: frozenset[int] | set[int] = frozenset(),
                   ) -> pd.DataFrame:
    """Every qualifying Earth-blind passage, one row each.

    ``nodes`` must carry ``pos``, ``label``, ``lon``, ``lat``, ``area_deg2``
    and ``track_id_<policy>``.  ``l0_deg`` and ``t_days`` are indexed by
    sequence position, not by ``frame_index``: the label cube has 2446
    positions where the contrast cube has 2928 frames, and conflating the two
    is a real bug this project has already made once.

    The rotation law is used to predict **where the region will be when its
    longitude comes back**, and for nothing else.  It is never fitted here and
    never fed back (hard rules 7 and 15); ``rotation.predict_lon`` reads the
    pre-registered law when ``law`` is None.
    """
    l0 = np.asarray(l0_deg, dtype=float)
    t = np.asarray(t_days, dtype=float)
    n_pos = l0.size
    if t.size != n_pos:
        raise ValueError(f"l0_deg has {n_pos} positions, t_days has {t.size}")

    tid_col = f"track_id_{policy}"
    if tid_col not in nodes.columns:
        raise ValueError(f"nodes carries no {tid_col!r}; "
                         f"columns are {sorted(nodes.columns)[:12]}...")

    nd = nodes.reset_index(drop=True)
    pos = nd["pos"].to_numpy(dtype=np.int64)
    lon = nd["lon"].to_numpy(dtype=float)
    lat = nd["lat"].to_numpy(dtype=float)
    area = nd["area_deg2"].to_numpy(dtype=float)
    tid = nd[tid_col].to_numpy()

    # -------------------------------------------------- 1. is this a crossing?
    # Earth-visible now, Earth-invisible one step later.  Purely geometric:
    # the region's own longitude is carried forward by the pre-registered law
    # (at most ~0.52 deg over 12 h -- about one working pixel), and L0 moves
    # because the Sun turned.  No edge is consulted, so a region whose
    # identity is lost AT the terminator still enters the denominator.
    here = near_side(lon, l0[pos], half_angle_deg)
    nxt = pos + 1
    ok = nxt < n_pos
    lon_next = np.full(lon.shape, np.nan)
    dt_next = np.where(ok, t[np.clip(nxt, 0, n_pos - 1)] - t[pos], np.nan)
    lon_next[ok] = rotation.predict_lon(lon[ok], lat[ok], dt_next[ok], law)
    there = np.zeros(lon.shape, dtype=bool)
    there[ok] = near_side(lon_next[ok], l0[nxt[ok]], half_angle_deg)
    is_crossing = here & ok & ~there

    # ------------------------------------------- 2. the qualifier (PRE only)
    # Nothing here may look past the crossing.  A denominator selected on what
    # happens afterwards contains only the passages identity already survived,
    # which is D26 rebuilt in a new shape.
    before = (nd.assign(_p=pos, _t=tid)
                .groupby("_t")["_p"].rank(method="min").to_numpy())
    n_before = before.astype(np.int64)          # 1 for the track's first node
    qual = is_crossing & (area >= float(area_min_deg2)) \
        & (n_before >= int(min_nodes_before))

    idx = np.flatnonzero(qual)
    if idx.size == 0:
        return pd.DataFrame({c: [] for c in CROSSING_COLUMNS})

    # ---------------------------------------- 3. when does the longitude come back?
    # Bounded forward scan.  A passage is ~13.5 d = ~27 positions at 12 h, so
    # `max_scan_positions` is generous; anything that does not return inside it
    # is truncated by the series and is flagged, never silently dropped.
    cp, cl, cla, clat = pos[idx], lon[idx], lat[idx], lat[idx]
    ret = np.full(idx.size, -1, dtype=np.int64)
    ret_lon = np.full(idx.size, np.nan)
    pending = np.ones(idx.size, dtype=bool)
    for step in range(1, int(max_scan_positions) + 1):
        q = cp + step
        live = pending & (q < n_pos)
        if not live.any():
            break
        dt = np.where(live, t[np.clip(q, 0, n_pos - 1)] - t[cp], np.nan)
        lp = np.full(idx.size, np.nan)
        lp[live] = rotation.predict_lon(cl[live], clat[live], dt[live], law)
        back = np.zeros(idx.size, dtype=bool)
        back[live] = near_side(lp[live], l0[q[live]], half_angle_deg)
        # A return only counts once the region has actually been away: a
        # region sitting ON the terminator can flicker across it within a
        # frame or two, and that is not a passage.
        hit = live & back & (dt >= float(min_blind_days))
        ret = np.where(hit & (ret < 0), q, ret)
        ret_lon = np.where(hit & np.isnan(ret_lon), lp, ret_lon)
        pending &= ~hit

    # ------------------------------------------- 4. was the passage OBSERVED?
    # The science series is not uniform: 95 of its steps exceed 0.6 d and the
    # largest is 10.5 d.  A passage whose blind interval straddles one of
    # those was unobserved for longer than the geometry says, and "did it
    # survive" is then being asked over an interval we did not watch.  This
    # is an observational property of the INTERVAL, not a property of the
    # outcome, so recording it does not breach the qualifier rule -- and the
    # rate is reported with and without, the way the wedge frames are.
    gapmax = np.zeros(idx.size)
    for k in range(idx.size):
        q = int(ret[k])
        if q < 0:
            gapmax[k] = np.nan
            continue
        seg = np.diff(t[int(cp[k]):q + 1])
        gapmax[k] = float(seg.max()) if seg.size else 0.0
    nominal = float(np.median(np.diff(t)))
    complete = np.isfinite(gapmax) & (gapmax <= 1.5 * nominal)

    tol = max(1, int(round(float(return_tolerance_days)
                           / max(float(np.median(np.diff(t))), 1e-9))))
    returns = ret >= 0
    blind = np.where(returns, t[np.clip(ret, 0, n_pos - 1)] - t[cp], np.nan)

    out = pd.DataFrame({
        "crossing_id": np.arange(idx.size, dtype=np.int64),
        "policy": str(policy),
        "set_tag": (str(nd["set_tag"].iloc[0])
                    if "set_tag" in nd.columns and len(nd) else ""),
        "pos": cp,
        "label": nd["label"].to_numpy()[idx],
        "frame_index": (nd["frame_index"].to_numpy()[idx]
                        if "frame_index" in nd.columns else cp),
        "lon": cl, "lat": cla, "area_deg2": area[idx],
        "track_id": tid[idx],
        "n_nodes_before": n_before[idx],
        "area_at_crossing": area[idx],
        "return_pos": ret,
        "return_pos_lo": np.where(returns, np.maximum(ret - tol, cp + 1), -1),
        "return_pos_hi": np.where(returns, np.minimum(ret + tol, n_pos - 1), -1),
        "blind_days": blind,
        "lon_predicted_at_return": ret_lon,
        "returns_within_series": returns,
        "crossing_on_wedge_frame": np.isin(cp, list(wedge_pos)),
        "max_cadence_gap_days": gapmax,
        "blind_interval_complete": complete,
    })
    return out.reset_index(drop=True)
