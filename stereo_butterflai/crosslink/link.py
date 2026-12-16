"""W6 stage 2: join a KMAS group-day to an EUV TRACK, through the label map.

W4's benchmark answered "did the detector find this group" and stopped at the
frame.  W6 needs the next hop -- *which region*, over its whole life -- so the
join runs all the way to a track id:

    group-day  --nearest frame, +-12 h-->  (frame, label)
               --the stored label map ---->  a W5 lineage node
               --the node's own columns -->  track_id_strict,
                                             track_id_dominant_parent

**Containment, and nothing softer.**  A group is linked if its (lon, lat)
pixel falls INSIDE the object's footprint, tested against the label array.
Not a bounding box -- a box is not a footprint.  Not a radius, and never a
nearest-object fallback, which would turn containment into proximity: the rule
OUTLINE section 6(a) explicitly rejected, because EUV plage is systematically
larger than its sunspot group and a fixed radius is the wrong instrument.

**Nearest frame, not every frame in the window.**  At a 12 h cadence a +-12 h
window catches two frames, and counting one group twice would weight it double
for no reason other than cadence.  A group-day outside every frame's window is
dropped and COUNTED: that is a property of coverage, not a detection failure,
and conflating the two is how recall gets understated.

**Multiplicity is a measurement, not a problem.**  An EUV object may contain
several KMAS groups -- W4 measured 46.74% of recovered group-days sitting in
an object holding two or more -- so the table is per (group-day, track set)
and ``groups_in_object`` travels with every row.  OUTLINE section 0 calls that
multiplicity itself a measurement.

**Near-side-ness comes from our own geometry.**  ``grid.L0`` and W2's
ephemeris, never KMAS's ``dist_center``, which spans 0-177 and cannot be an
on-disk angle (hard rule 11, conventions section 9).  And the covariate is
emission angle to the WINNING observer, never distance from the sub-Earth
point: a far-side object at STEREO-A disk centre is seen under better geometry
than a near-side object at Earth's limb.

**An empty label is not an object (D27).**  Labels are read out of the stored
map and joined to the node table; a label with no node is reported, never
invented.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .. import grid

__all__ = ["LINK_COLUMNS", "assign_to_frames", "labels_at",
           "link_frame_labels", "attach_tracks", "recall_by"]

#: The cross-link table's schema.  ``kmas_uid`` is the REPAIRED identifier
#: (D6); ``group_id`` rides along so a reader can get back to the source file.
LINK_COLUMNS = (
    "set_tag", "detector", "rung", "min_area_deg2", "policy_free",
    "frame_index", "pos", "t_obs", "dt_hours",
    "kmas_uid", "group_id", "id_reused", "lon", "lat", "area_corr",
    "label", "recovered", "object_area_deg2", "groups_in_object",
    "mu_to_winner", "winner", "object_mu_centroid", "near_side",
    "lon_minus_l0",
    "track_id_strict", "track_id_dominant_parent",
)


def assign_to_frames(kmas: pd.DataFrame, frames: pd.DataFrame, *,
                     window_h: float = 12.0) -> pd.DataFrame:
    """One group-day to its NEAREST science frame, within ``window_h``.

    ``frames`` needs ``frame_index`` and ``t_obs``; its row POSITION is the
    position in the label cube, so it must be the same frame table the label
    cube was written from.  The returned frame carries ``pos`` and
    ``dt_hours``, and ``attrs['unbenchmarkable_group_days']`` counts what fell
    outside every window.

    Deliberately the same rule, and the same reasoning, as W4's
    ``benchmark.assign_to_frames``: if the two disagreed about which frame a
    group-day belongs to, recall and the cross-link would be describing
    different data while appearing to describe the same.
    """
    f = frames.reset_index(drop=True)
    ft = pd.to_datetime(f["t_obs"], utc=True).to_numpy()
    kt = pd.to_datetime(kmas["t_obs"], utc=True).to_numpy()
    order = np.argsort(ft)
    ft_sorted = ft[order]
    pos_sorted = np.arange(len(f))[order]
    fi_sorted = f["frame_index"].to_numpy()[order]

    ins = np.searchsorted(ft_sorted, kt)
    lo = np.clip(ins - 1, 0, len(ft_sorted) - 1)
    hi = np.clip(ins, 0, len(ft_sorted) - 1)
    d_lo = (kt - ft_sorted[lo]) / np.timedelta64(1, "h")
    d_hi = (kt - ft_sorted[hi]) / np.timedelta64(1, "h")
    take_lo = np.abs(d_lo) <= np.abs(d_hi)
    which = np.where(take_lo, lo, hi)
    dt = np.where(take_lo, d_lo, d_hi)

    out = kmas.copy()
    out["pos"] = pos_sorted[which]
    out["frame_index"] = fi_sorted[which]
    out["dt_hours"] = dt
    keep = np.abs(out["dt_hours"].to_numpy()) <= float(window_h)
    dropped = int((~keep).sum())
    out = out.loc[keep].reset_index(drop=True)
    out.attrs["unbenchmarkable_group_days"] = dropped
    return out


def labels_at(labels: np.ndarray, lon, lat) -> np.ndarray:
    """The label under each (lon, lat), 0 where the pixel is background.

    ``labels`` is the UNDOUBLED map for one frame and one cell.  Membership is
    the whole rule: no radius, no second chance, no nearest-object fallback.
    """
    return labels[grid.lat_index(lat), grid.lon_index(lon)]


def link_frame_labels(labels: np.ndarray, sub: pd.DataFrame) -> pd.DataFrame:
    """Add ``label``, ``recovered``, ``object_area_deg2``, ``groups_in_object``.

    ``object_area_deg2`` is the cos(lat)-weighted area of the object the group
    landed in -- the same measure the tracker associates on, never a pixel
    count, because a working cell at |lat| 50 covers 0.64 of an equatorial one.
    """
    out = sub.copy()
    lab = labels_at(labels, out["lon"].to_numpy(), out["lat"].to_numpy())
    out["label"] = lab.astype(np.int64)
    out["recovered"] = out["label"].to_numpy() != 0

    # Object areas, once per FRAME rather than once per group, and in one
    # pass rather than one mask per label: a bincount weighted by the cell
    # area is the same sum and does not build an (nlat, nlon) boolean per
    # object.  Index 0 is background and is read by nobody.
    lat_ax = grid.working_lat()
    w = np.broadcast_to(grid.cell_area_deg2(lat_ax)[:, None],
                        labels.shape).ravel()
    flat = labels.ravel().astype(np.int64)
    area_of = np.bincount(flat, weights=w, minlength=int(flat.max()) + 1)
    lab_i = out["label"].to_numpy(dtype=np.int64)
    out["object_area_deg2"] = np.where(
        (lab_i > 0) & (lab_i < area_of.size), area_of[np.clip(
            lab_i, 0, max(area_of.size - 1, 0))], np.nan)

    # How many groups share this object ON THIS FRAME.  The blending
    # measurement, carried per row so no later statistic has to recompute it.
    counts = out.loc[out["recovered"], "label"].value_counts()
    out["groups_in_object"] = [int(counts.get(int(L), 0)) if L else 0
                               for L in out["label"]]
    return out


def attach_tracks(links: pd.DataFrame, nodes: pd.DataFrame) -> pd.DataFrame:
    """Join each linked (frame, label) to its W5 node and both track ids.

    The join key is ``(pos, label)``.  Labels carry NO identity -- they are
    connected-component indices reassigned every frame -- so the track id on
    the node is the only thing that does, and reading a label as an identity
    is the mistake OUTLINE records about every per-epoch EUV catalogue.

    A linked label with no node would mean the label map and the lineage graph
    disagree; it is left as a null track id and counted by the caller, never
    invented.
    """
    keep = ["pos", "label", "track_id_strict", "track_id_dominant_parent",
            "mu_centroid", "winner_centroid", "rotation"]
    have = [c for c in keep if c in nodes.columns]
    n = nodes[have].drop_duplicates(subset=["pos", "label"])
    return links.merge(n, on=["pos", "label"], how="left")


def recall_by(df: pd.DataFrame, *, by: str, bins: np.ndarray) -> pd.DataFrame:
    """Recovery fraction in bins of one covariate, with the counts behind it.

    The counts travel with the fraction because a recall of 1.00 from two
    groups and a recall of 1.00 from four hundred are not the same number.
    The error bar is binomial, ``sqrt(p(1-p)/n)``, so a bin with three groups
    cannot masquerade as a measurement.
    """
    b = pd.cut(df[by], bins=bins, include_lowest=True)
    g = df.groupby(b, observed=False)["recovered"]
    out = pd.DataFrame({"n": g.size(), "n_recovered": g.sum()})
    out["recall"] = out["n_recovered"] / out["n"].where(out["n"] > 0)
    p = out["recall"]
    out["recall_err"] = np.sqrt(p * (1 - p) / out["n"].where(out["n"] > 0))
    return out.reset_index().rename(columns={by: "bin"})
