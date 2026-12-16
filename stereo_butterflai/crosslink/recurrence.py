"""W6 stage 3: the KMAS recurrence linkage table.

**What it is.**  KMAS, like Greenwich and Debrecen, mints a NEW identifier for
a region that survives a far-side passage.  Our EUV tracking watches that
passage.  So for any two KMAS identities linked to the same continuously
tracked EUV object one or more rotations apart, we can assert they are the
**same physical region** -- and emit the recurrence flag that ButterflAI 2.0's
longitude report named as the missing piece:

    "Separating the two readings needs the area record, the polarity record,
     an explicit recurrence flag, or a lifetime criterion -- none of which the
     composite carries."

It repairs a defect in the sunspot record rather than only adding a catalogue
beside it, which is why OUTLINE calls it the project's most portable single
deliverable.

**IT IS NOT A SURVIVAL RATE, AND IT CANNOT BE ONE.**  A link exists only where
identity ALREADY carried across the passage; a region whose identity breaks at
the limb contributes no link at all, exactly as it contributes no transit.
That is defect **D26**'s shape (W5 report section 6), and
``preregistered.crosslink.recurrence.is_survival_statistic`` is validated
false so the shape is recorded in the config rather than only in prose.  A
real denominator is a pre-registration decision and OUTLINE assigns the
Headline A claim to W10.

**Two caveats travel with every row, per OUTLINE section 4 W6(b).**

1.  *The assertion inherits the tracker's merge/split policy*, so each row
    carries the lineage events it crossed, the policy it was made under, and
    its track set -- and the table is reported across the whole ladder and
    both pre-registered identity policies.  Asserting under one policy would
    put a free parameter under a published data product, and hazard H3 says
    the policy can decide the answer: ``strict`` and ``dominant_parent``
    differ by a factor 5.4 in the longest lifetime.
2.  *Defect D6 corrupts exactly this field*, so the ids are repaired before
    linkage (``kmas_repair.repair_ids``) and ``id_reused`` rides on every row
    so the table can be read with and without them.

**Purity, and the `clean` subset (PI decision Q1, 2026-12-16).**  Under
``dominant_parent`` the longest track runs 303.5 days and W5 section 2 showed
it is a large blended COMPLEX rather than a single active region; left alone
it would assert that dozens of unrelated groups are one.  So every row carries
``purity`` -- the largest number of distinct KMAS identities the track held at
one epoch -- and the PUBLISHED product is the ``clean`` subset, purity == 1,
named in the pre-registration BEFORE the run so the restriction cannot be read
as keeping the links that looked sensible afterwards.  The full table stays on
disk: deleting it would make the restriction invisible, which is the same
argument that keeps 1.6x / 4 deg2 in the W4 catalogue with ``licensed`` false.
"""

from __future__ import annotations

from itertools import combinations

import numpy as np
import pandas as pd

__all__ = ["RECURRENCE_COLUMNS", "track_purity", "assert_links"]

#: One row per asserted pair.
RECURRENCE_COLUMNS = (
    "set_tag", "detector", "rung", "min_area_deg2", "policy", "track_id",
    "uid_a", "uid_b", "group_id_a", "group_id_b",
    "t_a", "t_b", "days_apart", "rotations_apart",
    "n_far_side_nodes_between", "n_merge_nodes_between",
    "n_split_nodes_between", "n_nodes_between",
    "purity", "clean", "purity_local", "clean_local", "either_id_reused",
)

_ROTATION_DAYS = 27.2753


#: Two purity measures are computed and ONE of them decides.
#:
#: ``purity`` is the pre-registered one -- the largest number of distinct KMAS
#: identities the track held at one epoch, over its WHOLE life -- and
#: ``clean`` (purity == 1) is the published subset named in
#: ``preregistered.crosslink.recurrence.published_subset`` before the run.
#:
#: ``purity_local`` measures the same thing over only the span BETWEEN the two
#: sightings being asserted about.  It is the obvious alternative: a track can
#: be blended in a month that has nothing to do with the pair in question.  It
#: is REPORTED and it DECIDES NOTHING, because adopting it after seeing that
#: the pre-registered rule publishes six assertions at the product cell would
#: be choosing a looser rule from its answer -- which is the move the
#: pre-registration exists to prevent.  Switching is a re-registration and the
#: PI's.  This is the project's standing pattern: W4 ran the sigma-clipped
#: statistic beside the pre-registered plain one, let the pre-registered one
#: decide, and published both.
_PURITY_NOTE = "preregistered: whole-track; local: reported, decides nothing"


def track_purity(links: pd.DataFrame, *, track_col: str) -> pd.Series:
    """Largest number of distinct KMAS identities one track held AT ONE EPOCH.

    Concurrency is the right question, not the lifetime total: a track that
    picks up one group, loses it and picks up another a rotation later is
    exactly the recurrence being asserted, and must score 1.  A track holding
    two groups in the same frame is a blended envelope and must score 2.
    """
    g = links.dropna(subset=[track_col])
    if not len(g):
        return pd.Series(dtype=float)
    per_epoch = (g.groupby([track_col, "pos"])["kmas_uid"].nunique())
    return per_epoch.groupby(level=0).max()


def assert_links(links: pd.DataFrame, nodes: pd.DataFrame, *,
                 policy: str, min_rotations_apart: int = 1,
                 set_meta: dict | None = None) -> pd.DataFrame:
    """Every assertable pair of KMAS identities inside one EUV track.

    ``links`` is one track set's cross-link table (recovered rows only are
    used); ``nodes`` is that set's lineage node table, which supplies the
    evidence columns -- how much far side the track crossed between the two
    sightings, and how many merge and split nodes the assertion had to pass
    through.

    A pair qualifies when the two identities are distinct and their nearest
    sightings inside the track are at least ``min_rotations_apart`` rotations
    apart.  Nothing is filtered on purity here: purity is attached as a column
    and the ``clean`` flag marks the pre-registered published subset.
    """
    meta = dict(set_meta or {})
    track_col = f"track_id_{policy}"
    if track_col not in links.columns:
        raise ValueError(f"cross-link table has no {track_col!r}; "
                         "attach_tracks must run first")

    rec = links.loc[links["recovered"].to_numpy()].dropna(subset=[track_col])
    if not len(rec):
        return pd.DataFrame(columns=list(RECURRENCE_COLUMNS))

    purity = track_purity(rec, track_col=track_col)

    # The node side, indexed by track, so the evidence for a pair is read off
    # the graph rather than assumed from the two endpoints.
    nd = nodes.dropna(subset=[track_col]).copy()
    needed = ("near_side", "in_merge", "in_split", "pos")
    for c in needed:
        if c not in nd.columns:
            nd[c] = np.nan
    by_track = {int(k): v for k, v in nd.groupby(nd[track_col].astype(int))}

    rows = []
    for tid, g in rec.groupby(rec[track_col].astype(int)):
        uids = g["kmas_uid"].dropna().unique()
        if len(uids) < 2:
            continue
        # One sighting window per identity inside this track.
        span = g.groupby("kmas_uid").agg(
            t_first=("t_obs", "min"), t_last=("t_obs", "max"),
            pos_first=("pos", "min"), pos_last=("pos", "max"),
            gid=("group_id", "first"), reused=("id_reused", "any"))
        tn = by_track.get(int(tid))
        for a, b in combinations(sorted(span.index), 2):
            ra, rb = span.loc[a], span.loc[b]
            # Order by time, then measure the GAP between the sightings --
            # last of the earlier to first of the later.
            if ra["t_first"] > rb["t_first"]:
                ra, rb, a, b = rb, ra, b, a
            days = (rb["t_first"] - ra["t_last"]).total_seconds() / 86400.0
            rot = days / _ROTATION_DAYS
            if rot < float(min_rotations_apart):
                continue

            between = {}
            if tn is not None:
                m = ((tn["pos"].to_numpy() >= int(ra["pos_last"]))
                     & (tn["pos"].to_numpy() <= int(rb["pos_first"])))
                sub = tn.loc[m]
                between = {
                    "n_nodes_between": int(len(sub)),
                    "n_far_side_nodes_between": int(
                        (~sub["near_side"].fillna(True).to_numpy(dtype=bool)).sum()),
                    "n_merge_nodes_between": int(
                        sub["in_merge"].fillna(False).to_numpy(dtype=bool).sum()),
                    "n_split_nodes_between": int(
                        sub["in_split"].fillna(False).to_numpy(dtype=bool).sum()),
                }
            pur = int(purity.get(int(tid), 1))
            # The local alternative, reported beside it and deciding nothing.
            win = g.loc[(g["pos"].to_numpy() >= int(ra["pos_last"]))
                        & (g["pos"].to_numpy() <= int(rb["pos_first"]))]
            pur_loc = (int(win.groupby("pos")["kmas_uid"].nunique().max())
                       if len(win) else 1)
            rows.append({
                **meta, "policy": policy, "track_id": int(tid),
                "uid_a": a, "uid_b": b,
                "group_id_a": ra["gid"], "group_id_b": rb["gid"],
                "t_a": ra["t_last"], "t_b": rb["t_first"],
                "days_apart": float(days), "rotations_apart": float(rot),
                "n_nodes_between": between.get("n_nodes_between", 0),
                "n_far_side_nodes_between": between.get(
                    "n_far_side_nodes_between", 0),
                "n_merge_nodes_between": between.get(
                    "n_merge_nodes_between", 0),
                "n_split_nodes_between": between.get(
                    "n_split_nodes_between", 0),
                "purity": pur, "clean": pur == 1,
                "purity_local": pur_loc, "clean_local": pur_loc == 1,
                "either_id_reused": bool(ra["reused"]) or bool(rb["reused"]),
            })

    out = pd.DataFrame(rows)
    for c in RECURRENCE_COLUMNS:
        if c not in out.columns:
            out[c] = pd.Series(dtype="object")
    return out[list(RECURRENCE_COLUMNS)]
