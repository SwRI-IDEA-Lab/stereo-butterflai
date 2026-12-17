"""W10 / Headline A: the passage denominator and the three survival rungs.

The tests that matter here are not the arithmetic ones.  They are the ones
that pin the two properties the whole workstream rests on:

* **the denominator does not condition on the outcome** -- a region that
  vanishes at the terminator and is never seen again must still produce a
  passage row, or W10 has rebuilt defect D26 one layer down;
* **the vacuous statistic cannot come back** -- ``survived_transit`` is
  refused by the schema, so it cannot re-enter through W10's own product.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from stereo_butterflai.catalog import survival_schema as S
from stereo_butterflai.track import passages as P
from stereo_butterflai.track import survival as V

HALF = 90.0
L0_RATE = -13.166           # deg/day, as W2's ephemeris actually runs
CADENCE = 0.5               # days


def _series(n_pos: int = 90, l0_start: float = 200.0):
    t = np.arange(n_pos) * CADENCE
    l0 = np.mod(l0_start + L0_RATE * t, 360.0)
    return t, l0


def _nodes(rows, set_tag="test_set"):
    """rows: (pos, label, lon, lat, area, tid_strict, tid_dp)."""
    df = pd.DataFrame(rows, columns=["pos", "label", "lon", "lat",
                                     "area_deg2", "track_id_strict",
                                     "track_id_dominant_parent"])
    df["frame_index"] = df["pos"]
    df["set_tag"] = set_tag
    return df


def _edges(rows):
    """rows: (pos_from, label_from, pos_to, label_to, frac_p, frac_c)."""
    cols = ["pos_from", "label_from", "pos_to", "label_to",
            "frac_of_parent", "frac_of_child"]
    df = pd.DataFrame(rows, columns=cols)
    df["mutual"] = True
    return df


# ------------------------------------------------------------------ geometry

def test_near_side_wraps_at_carrington_zero():
    """A region at 359 and an L0 of 2 are 3 deg apart, not 357 (D12's axis)."""
    assert P.near_side(359.0, 2.0, HALF)
    assert P.near_side(1.0, 359.0, HALF)
    assert not P.near_side(180.0, 0.0, HALF)


def test_a_crossing_is_geometry_and_needs_no_detection_after_it():
    """THE PROPERTY W10 RESTS ON.

    A region seen exactly once, at its last Earth-visible epoch, and never
    detected again, must still produce a passage row.  If it did not, the
    denominator would contain only the passages identity survived -- which
    is defect D26 rebuilt one layer down, and the reason this workstream
    exists at all.
    """
    t, l0 = _series()
    # Put one node right at the west terminator and give it NO successor.
    pos = 20
    lon = float(np.mod(l0[pos] + HALF - 1.0, 360.0))   # just inside the limb
    nd = _nodes([(pos, 1, lon, 0.0, 100.0, 7, 7)])
    out = P.find_crossings(nd, l0_deg=l0, t_days=t, policy="strict",
                           half_angle_deg=HALF, min_blind_days=5.0,
                           return_tolerance_days=2.0)
    assert len(out) == 1, "a region that dies at the terminator must still " \
                          "enter the denominator"
    r = out.iloc[0]
    assert bool(r.returns_within_series)
    assert 13.0 < float(r.blind_days) < 14.5, float(r.blind_days)


def test_a_node_in_mid_disc_is_not_a_crossing():
    t, l0 = _series()
    pos = 20
    nd = _nodes([(pos, 1, float(l0[pos]), 0.0, 100.0, 7, 7)])
    out = P.find_crossings(nd, l0_deg=l0, t_days=t, policy="strict",
                           half_angle_deg=HALF)
    assert len(out) == 0


def test_terminator_flicker_is_not_a_passage():
    """min_blind_days exists because a region ON the terminator can cross
    back and forth within a frame or two.  A real passage is ~13.7 d."""
    t, l0 = _series()
    pos = 20
    lon = float(np.mod(l0[pos] + HALF - 1.0, 360.0))
    nd = _nodes([(pos, 1, lon, 0.0, 100.0, 7, 7)])
    out = P.find_crossings(nd, l0_deg=l0, t_days=t, policy="strict",
                           half_angle_deg=HALF, min_blind_days=5.0)
    # The first geometric re-entry is immediate (it is still at the edge);
    # min_blind_days must push the recorded return to the real one.
    assert float(out.iloc[0].blind_days) >= 5.0


def test_the_qualifier_may_not_see_past_the_crossing():
    """`n_nodes_before` counts the track's history BEFORE the crossing only.

    A region with a long future and no past must not be admitted by a
    lifetime qualifier: that would be selecting the denominator on the
    outcome.
    """
    t, l0 = _series()
    pos = 20
    lon = float(np.mod(l0[pos] + HALF - 1.0, 360.0))
    # One node at the crossing, three AFTER it, none before.
    rows = [(pos, 1, lon, 0.0, 100.0, 7, 7)]
    rows += [(pos + k, 1, lon, 0.0, 100.0, 7, 7) for k in (1, 2, 3)]
    nd = _nodes(rows)
    strict = P.find_crossings(nd, l0_deg=l0, t_days=t, policy="strict",
                              half_angle_deg=HALF, min_nodes_before=2)
    assert len(strict) == 0, "a future is not a history"
    loose = P.find_crossings(nd, l0_deg=l0, t_days=t, policy="strict",
                             half_angle_deg=HALF, min_nodes_before=1)
    assert len(loose) == 1
    assert int(loose.iloc[0].n_nodes_before) == 1


def test_the_area_qualifier_is_applied_at_the_crossing_epoch():
    t, l0 = _series()
    pos = 20
    lon = float(np.mod(l0[pos] + HALF - 1.0, 360.0))
    nd = _nodes([(pos, 1, lon, 0.0, 20.0, 7, 7)])
    assert len(P.find_crossings(nd, l0_deg=l0, t_days=t, policy="strict",
                                half_angle_deg=HALF, area_min_deg2=30.0)) == 0
    assert len(P.find_crossings(nd, l0_deg=l0, t_days=t, policy="strict",
                                half_angle_deg=HALF, area_min_deg2=15.0)) == 1


# ------------------------------------------------------------------- the rungs

def test_s2_edge_mask_is_a_pure_predicate_over_stored_columns():
    e = _edges([(0, 1, 1, 1, 0.50, 0.10),     # real merge partner
                (0, 2, 1, 1, 0.05, 0.05),     # grazing contact
                (0, 3, 1, 1, 0.10, 0.30)])    # real, via the child's share
    e["mutual"] = False
    got = V.s2_edge_mask(e, 0.20)
    assert list(got) == [True, False, True]


def test_s2_also_follows_a_small_but_mutual_link():
    """S1 must imply S2, and a mutual-maximum link can be a TINY overlap.

    28 of one set's 21 109 strict identity edges sit below the 0.20
    fraction, so without the union the ladder would not be ordered --
    verify_w10.py caught exactly that.
    """
    e = _edges([(0, 1, 1, 1, 0.05, 0.05)])
    e["mutual"] = True
    assert list(V.s2_edge_mask(e, 0.20)) == [True]
    e["mutual"] = False
    assert list(V.s2_edge_mask(e, 0.20)) == [False]


def test_max_reachable_pos_follows_merges_and_splits():
    nd = _nodes([(0, 1, 10.0, 0.0, 100.0, 1, 1),
                 (1, 1, 10.0, 0.0, 100.0, 2, 1),
                 (2, 1, 10.0, 0.0, 100.0, 3, 1),
                 (5, 9, 99.0, 0.0, 100.0, 9, 9)])
    e = _edges([(0, 1, 1, 1, 0.9, 0.9), (1, 1, 2, 1, 0.9, 0.9)])
    reach = V.max_reachable_pos(nd, e, V.s2_edge_mask(e, 0.20))
    assert list(reach) == [2, 2, 2, 5]


def test_s1_is_a_lower_bound_on_s2():
    """A region that merges away loses S1 and keeps S2 -- hazard H3, sized.

    This is the gap the ladder exists to show: under `strict` a single
    merge on the far side ends a life, while the physical region is still
    connected and still there.
    """
    t, l0 = _series()
    p = 20
    lon = float(np.mod(l0[p] + HALF - 1.0, 360.0))
    ret = p + 28                       # ~14 d later, back in view
    rows = [(p, 1, lon, 0.0, 100.0, 1, 1)]
    # strict mints a NEW track id at the merge; dominant_parent carries on.
    for k in range(1, 29):
        rows.append((p + k, 1, lon, 0.0, 100.0, 2 if k > 3 else 1, 1))
    nd = _nodes(rows)
    e = _edges([(p + k, 1, p + k + 1, 1, 0.9, 0.9) for k in range(28)])
    cr = P.find_crossings(nd, l0_deg=l0, t_days=t, policy="strict",
                          half_angle_deg=HALF, min_blind_days=5.0)
    assert len(cr) == 1 and int(cr.iloc[0].return_pos) <= ret + 4

    s1 = V.s1_survived(cr, nd, "strict")
    mask = V.s2_edge_mask(e, 0.20)
    s2 = V.s2_survived(cr, nd, V.max_reachable_pos(nd, e, mask))
    assert not bool(s1[0]), "strict should lose identity at the merge"
    assert bool(s2[0]), "the region is still connected, so S2 must hold"


def test_s2_refuses_a_return_window_an_edge_could_step_over():
    """`max_reachable_pos` reports a maximum, which only answers the window
    question if no single edge can leap the window.  The code asserts that
    rather than assuming it."""
    nd = _nodes([(0, 1, 10.0, 0.0, 100.0, 1, 1)])
    cr = pd.DataFrame({"crossing_id": [0], "pos": [0], "label": [1],
                       "return_pos": [10], "return_pos_lo": [10],
                       "return_pos_hi": [11],
                       "returns_within_series": [True]})
    with pytest.raises(ValueError, match="steps OVER the window"):
        V.s2_survived(cr, nd, np.array([0]), max_gap_frames=2)


def test_s3_matches_a_place_and_ignores_lineage():
    nd = _nodes([(0, 1, 10.0, 5.0, 100.0, 1, 1),
                 (30, 2, 11.0, 5.5, 120.0, 99, 99)])   # unrelated track
    cr = pd.DataFrame({"crossing_id": [0], "lat": [5.0],
                       "lon_predicted_at_return": [10.0],
                       "area_at_crossing": [100.0],
                       "return_pos_lo": [29], "return_pos_hi": [31],
                       "returns_within_series": [True]})
    assert bool(V.s3_survived(cr, nd, tol_lat_deg=2.0, tol_lon_deg=3.0)[0])
    # too tight, and the same data says no
    assert not bool(V.s3_survived(cr, nd, tol_lat_deg=0.1, tol_lon_deg=0.1)[0])
    # right place, wrong size
    assert not bool(V.s3_survived(cr, nd, tol_lat_deg=2.0, tol_lon_deg=3.0,
                                  area_ratio_range=(2.0, 4.0))[0])


def test_s3_wraps_across_carrington_zero():
    nd = _nodes([(30, 2, 359.0, 0.0, 100.0, 9, 9)])
    cr = pd.DataFrame({"crossing_id": [0], "lat": [0.0],
                       "lon_predicted_at_return": [1.0],
                       "area_at_crossing": [100.0],
                       "return_pos_lo": [29], "return_pos_hi": [31],
                       "returns_within_series": [True]})
    assert bool(V.s3_survived(cr, nd, tol_lat_deg=1.0, tol_lon_deg=3.0)[0])


def test_purity_counts_the_identities_a_complex_carries():
    """Two regions cross, merge on the far side, and come back as one.

    S2 says both survived.  Purity says the answer is about a complex, and
    that is why it is reported beside the headline.
    """
    nd = _nodes([(0, 1, 10.0, 0.0, 100.0, 1, 1),
                 (0, 2, 12.0, 0.0, 100.0, 2, 2),
                 (1, 3, 11.0, 0.0, 200.0, 3, 1)])
    e = _edges([(0, 1, 1, 3, 0.9, 0.5), (0, 2, 1, 3, 0.9, 0.5)])
    cr = pd.DataFrame({"crossing_id": [0, 1], "pos": [0, 0], "label": [1, 2],
                       "return_pos_hi": [1, 1]})
    pur = V.passage_purity(cr, nd, e, V.s2_edge_mask(e, 0.20))
    assert list(pur["purity"]) == [2, 2]
    assert not pur["purity_saturated"].any()


# ------------------------------------------------------------------ the schema

def _good_table(n=2):
    return pd.DataFrame({
        "crossing_id": range(n), "policy": ["strict", "dominant_parent"][:n],
        "set_tag": ["s"] * n, "area_min_deg2": [30.0] * n,
        "min_nodes_before": [2] * n, "min_blind_days": [5.0] * n,
        "s1_track_identity": [True, False][:n],
        "s2_lineage_connectivity": [True, True][:n],
        "s3_spatial_recurrence": [True, True][:n],
        "purity": [1, 2][:n], "clean": [True, False][:n],
    })


def test_the_schema_refuses_the_vacuous_statistic():
    df = _good_table()
    df["survived_transit"] = True
    with pytest.raises(ValueError, match="vacuous by construction"):
        S.validate(df, policies=("strict", "dominant_parent"),
                   primary_definition="s2_lineage_connectivity",
                   keep_full_table=True)


def test_the_schema_requires_all_three_rungs():
    df = _good_table().drop(columns=["s1_track_identity"])
    with pytest.raises(ValueError, match="missing rungs"):
        S.validate(df, policies=("strict", "dominant_parent"),
                   primary_definition="s2_lineage_connectivity",
                   keep_full_table=True)


def test_the_schema_requires_both_policies():
    df = _good_table(1)
    with pytest.raises(ValueError, match="free parameter under the headline"):
        S.validate(df, policies=("strict", "dominant_parent"),
                   primary_definition="s2_lineage_connectivity",
                   keep_full_table=True)


def test_the_schema_refuses_a_table_whose_unclean_rows_were_dropped():
    df = _good_table()
    df = df.assign(purity=[1, 1], clean=[True, True])
    with pytest.raises(ValueError, match="DROPPED"):
        S.validate(df, policies=("strict", "dominant_parent"),
                   primary_definition="s2_lineage_connectivity",
                   keep_full_table=True)


def test_the_schema_accepts_a_good_table_and_an_empty_one():
    S.validate(_good_table(), policies=("strict", "dominant_parent"),
               primary_definition="s2_lineage_connectivity",
               keep_full_table=True)
    S.validate(_good_table().iloc[:0], policies=("strict",),
               primary_definition="s2_lineage_connectivity",
               keep_full_table=True)
