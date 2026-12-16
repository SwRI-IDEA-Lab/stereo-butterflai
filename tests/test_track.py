"""W5: rotation, association, lineage, tracks, drift and the schema.

The fixture is doing the heavy lifting here, and that is deliberate: it was
built in W0 with a merge, a split, a birth, a death and a seam-straddling
region precisely so that lineage could be tested against a designed answer
before any real frame was touched.
"""

from __future__ import annotations

import ast
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from stereo_butterflai import grid
from stereo_butterflai.catalog import track_schema
from stereo_butterflai.config import (CONFIG_PATH, DETECT_SECTIONS,
                                      PHOTOMETRY_SECTIONS, PROMOTION_SECTIONS,
                                      TRACK_SECTIONS, UPGRADE_SECTIONS,
                                      load_config, section_hash)
from stereo_butterflai.detect import baseline
from stereo_butterflai.track import associate, drift, lineage, metrics, rotation
from stereo_butterflai.track import tracks as T

ROOT = Path(__file__).resolve().parent.parent
TRKR = load_config().preregistered.tracker


# --------------------------------------------------------------- helpers
def _fixture_lineage(max_gap=2, min_fraction=0.20, law="howard"):
    import sys
    sys.path.insert(0, str(ROOT / "pipelines"))
    from make_fixtures import build
    frames, truth, tedges = build()
    labs = [baseline.detect(frames[i], 1.9, 15.0)[0] for i in range(len(frames))]
    fr = pd.DataFrame({
        "frame_index": np.arange(len(frames)),
        "t_obs": pd.date_range("2012-06-01T00:06", periods=len(frames),
                               freq="12h", tz="UTC")})
    e, n = lineage.build_lineage(lambda p: labs[p], fr, law=law,
                                 max_gap_frames=max_gap,
                                 min_fraction=min_fraction)
    return labs, fr, truth, tedges, e, n


# -------------------------------------------------------------- rotation
def test_the_carrington_frame_is_the_rigid_model_exactly():
    """Not a transcribed 14.1844: the two cannot drift if they are one call."""
    assert rotation.carrington_drift([0.0, 30.0, 60.0], "rigid") == pytest.approx(0.0)
    assert rotation.carrington_rate() == pytest.approx(14.1844, abs=1e-4)


def test_drift_over_one_step_is_small_against_an_object_and_large_over_a_rotation():
    """The measured justification for `predict_for: gap_closing_only`.

    Worst case over all four laws and |lat| <= 60 is 2.66 deg/day, so 1.33 deg
    in one 12 h step -- about a THIRD of the linear size of the smallest
    licensed object (sqrt(15 deg2) = 3.87 deg), which is why overlap survives
    a step with no prediction at all.  Over a rotation the same drift reaches
    tens of degrees, which is why a GAP needs one.
    """
    worst = float(np.max(np.abs([rotation.carrington_drift(lat, law)
                                 for lat in (0, 20, 40, 60)
                                 for law in rotation.available_laws()])))
    obj = np.sqrt(15.0)                       # the primary cell's area floor
    assert worst * 0.5 < 0.5 * obj, (
        "if one step's drift ever approached an object's own size, "
        "frame-to-frame association would need prediction and the "
        "pre-registration would have to change")
    assert worst * 27.0 > 10 * obj, "but a gap of a rotation certainly does"


def test_a_rotation_law_must_be_pre_registered():
    with pytest.raises(ValueError, match="not pre-registered"):
        rotation.carrington_drift(0.0, "newton")


def test_the_frame_cancels_in_the_drift():
    """Synodic subtracts a constant from BOTH terms, so the drift is the same."""
    sid = rotation._rate(25.0, "howard", "sidereal") - rotation._rate(0.0, "rigid", "sidereal")
    syn = rotation._rate(25.0, "howard", "synodic") - rotation._rate(0.0, "rigid", "synodic")
    assert float(sid) == pytest.approx(float(syn), abs=1e-9)


def test_prediction_wraps_at_the_seam():
    assert 0.0 <= float(rotation.predict_lon(359.9, 0.0, 10.0)) < 360.0
    assert float(rotation.predict_lon(0.1, 40.0, 1.0)) > 350.0   # drifted back


def test_rotation_must_never_import_drift():
    """Hard rule 7, structurally: a measured law may not become a predictor.

    This is the guard that stops W5's own output being fed back into its own
    prediction -- the 2003 error.  It reads the source rather than trusting a
    docstring, because a docstring cannot fail.
    """
    src = (ROOT / "stereo_butterflai" / "track" / "rotation.py").read_text()
    tree = ast.parse(src)
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module:
            assert "drift" not in node.module
            for alias in node.names:
                assert alias.name != "drift"
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert "drift" not in alias.name


# ------------------------------------------------------------- association
def test_overlap_is_wrap_safe_without_doubling():
    """D12's doubling is for NEIGHBOURHOOD ops; an intersection is pointwise."""
    a = np.zeros((grid.WORKING_NLAT, grid.WORKING_NLON), dtype=np.int16)
    b = np.zeros_like(a)
    a[220:230, :6] = 1
    a[220:230, -6:] = 1                      # one object across lon 0/360
    b[220:230, :8] = 1
    b[220:230, -4:] = 1
    t = associate.overlap_table(a, b)
    assert len(t) == 1
    assert t.iloc[0]["inter_deg2"] > 0
    assert t.iloc[0]["iou"] > 0.5


def test_overlap_is_cos_lat_weighted_not_a_pixel_count():
    """A block at |lat| 50 must not weigh the same as one at the equator."""
    a = np.zeros((grid.WORKING_NLAT, grid.WORKING_NLON), dtype=np.int16)
    lat = grid.working_lat()
    eq = int(np.argmin(np.abs(lat - 0.0)))
    hi = int(np.argmin(np.abs(lat - 50.0)))
    a[eq:eq + 10, 100:110] = 1
    a[hi:hi + 10, 300:310] = 2
    areas = associate.label_areas(a)
    assert areas[2] < areas[1] * 0.70, "a pixel count would make these equal"
    expect = (areas[1] * np.cos(np.radians(lat[hi:hi + 10])).mean()
              / np.cos(np.radians(lat[eq:eq + 10])).mean())
    assert areas[2] == pytest.approx(expect, rel=1e-6)


def test_the_gap_shift_rolls_rather_than_falling_off_the_map():
    a = np.zeros((grid.WORKING_NLAT, grid.WORKING_NLON), dtype=bool)
    a[220:230, :5] = True
    b = np.zeros((grid.WORKING_NLAT, grid.WORKING_NLON), dtype=np.int16)
    b[220:230, -5:] = 1
    t = associate.shifted_label_overlaps(a, b, -5)
    assert len(t) == 1 and t.iloc[0]["frac_of_child"] == pytest.approx(1.0)


# ----------------------------------------------------------------- lineage
def test_the_fixtures_designed_merge_and_split_are_recovered():
    labs, fr, truth, tedges, e, n = _fixture_lineage()
    for i in range(len(labs)):
        assert int(labs[i].max()) == len(truth[truth.frame == i])
    kinds = e.groupby(["pos_from", "pos_to"])["kind"].agg(
        lambda s: set(s)).to_dict()
    assert "merge" in kinds[(3, 4)], "the designed merge at frames 3->4"
    assert "split" in kinds[(5, 6)], "the designed split at frames 5->6"
    births = n[n.is_birth & (n.pos > 0)]
    deaths = n[n.is_death & (n.pos < len(labs) - 1)]
    assert list(births["pos"]) == [2], "object 4 is born at frame 2"
    assert list(deaths["pos"]) == [5], "object 4 dies after frame 5"


def test_labels_are_reassigned_every_frame_and_the_tracker_does_not_care():
    """Per-frame labels carry NO identity -- that is the whole point of W5."""
    labs, fr, _, _, e, _ = _fixture_lineage()
    swapped = e[(e.pos_from == 2) & (e.label_from != e.label_to)]
    assert len(swapped), ("the fixture renumbers objects between frames; if "
                          "this ever stops being true the test is weaker, "
                          "not the code")


def test_a_clipped_frame_makes_no_phantom_nodes():
    """An empty label is not an object -- the near-side-blinded control's bug.

    Detection numbers its output 1..n with no gaps, so this never arises on
    a detected frame.  The blinded control CLIPS the far side out of a
    stored label map, which leaves holes in the numbering.  A phantom node
    with a NaN centroid and zero area overlaps nothing, so it becomes a
    single-node track of its own; left in, it inflated the control to a
    median of 25 identities per region, measuring the hole, not the blinding.
    """
    labs, fr, _, _, _, _ = _fixture_lineage()

    def clipped(pos):
        lab = labs[pos].copy()
        lab[lab == 1] = 0            # punch a hole in the NUMBERING
        return lab

    e, n = lineage.build_lineage(clipped, fr, law="howard", max_gap_frames=2,
                                 min_fraction=0.20)
    assert len(n), "the other objects must still be tracked"
    assert 1 not in set(n["label"]), "the cleared label must not appear"
    assert n["area_deg2"].gt(0).all(), "no zero-area node may exist"
    assert n[["lon", "lat"]].notna().all().all(), "no NaN centroid may exist"
    assert not len(e) or set(e["label_from"]) | set(e["label_to"]) <= set(n["label"])


def test_no_edge_exceeds_the_gap_horizon():
    for horizon in (0, 1, 3):
        _, _, _, _, e, _ = _fixture_lineage(max_gap=horizon)
        if len(e):
            assert int(e["gap_frames"].max()) <= horizon


def test_the_tracker_scores_the_fixture_perfectly():
    labs, fr, truth, tedges, e, n = _fixture_lineage()
    gt_nodes = {(int(r.frame), int(r.gt_id)) for r in truth.itertuples()}
    gt_edges = set()
    for i in range(len(labs) - 1):
        a = {int(r.gt_id) for r in truth[truth.frame == i].itertuples()}
        b = {int(r.gt_id) for r in truth[truth.frame == i + 1].itertuples()}
        gt_edges |= {((i, g), (i + 1, g)) for g in a & b}
    for r in tedges.itertuples():
        if r.kind in ("merge", "split"):
            gt_edges.add(((int(r.frame_from), int(r.id_from)),
                          (int(r.frame_to), int(r.id_to))))
    matching = {}
    for r in truth.itertuples():
        lab = int(metrics.match_by_containment(labs[int(r.frame)], r.lon, r.lat))
        if lab:
            matching[(int(r.frame), int(r.gt_id))] = (int(r.frame), lab)
    res = metrics.aogm(
        gt_nodes, gt_edges,
        {(int(x.pos), int(x.label)) for x in n.itertuples()},
        {((int(x.pos_from), int(x.label_from)),
          (int(x.pos_to), int(x.label_to))) for x in e.itertuples()},
        matching)
    assert res["tra"] == pytest.approx(1.0), res


def test_tracking_backwards_gives_the_same_edges_on_the_fixture():
    labs, fr, _, _, e, _ = _fixture_lineage()
    rev, _ = lineage.build_lineage(lambda p: labs[::-1][p], fr, law="howard",
                                   max_gap_frames=2, min_fraction=0.20)
    agree = metrics.reverse_agreement(e, rev, len(labs))
    assert agree["jaccard"] == pytest.approx(1.0)


# ------------------------------------------------------------------ tracks
def test_the_two_policies_differ_exactly_at_merges_and_splits():
    labs, fr, _, _, e, n = _fixture_lineage()
    l0 = np.zeros(len(labs))
    out = {}
    for pol in T.POLICIES:
        s = T.summarise(T.assign_tracks(n, e, pol), e, policy=pol,
                        frames=fr, l0_deg=l0)
        out[pol] = s
    assert len(out["strict"]) > len(out["dominant_parent"]), (
        "terminating identity at every event must give MORE, shorter tracks")
    # The dominant parent carries one identity straight through both events.
    longest = out["dominant_parent"]["n_nodes"].max()
    assert longest == len(labs)
    assert out["strict"]["n_nodes"].max() == len(labs), (
        "the seam object never merges, so it survives under both policies")


def test_identity_edges_are_a_matching_under_both_policies():
    labs, fr, _, _, e, n = _fixture_lineage()
    for pol in T.POLICIES:
        T.assign_tracks(n, e, pol)          # raises if a node gets two parents


def test_a_far_side_transit_needs_near_side_on_both_sides():
    assert T._transits([True, False, True]) == (1, 2, 1)
    assert T._transits([False, True, True, False]) == (0, 2, 2)
    assert T._transits([True, False, True, False, True]) == (2, 3, 2)
    assert T._transits([False, False]) == (0, 0, 2)


def test_the_pre_registered_survival_statistic_is_vacuous_and_stays_that_way():
    """Defect D26, pinned so nobody can quietly make it look like a result.

    `survived_transit` is `n_far_side_transits > 0`, and a transit is DEFINED
    as a far-side run with near-side nodes on both sides INSIDE one track.
    So the statistic has no failure mode: wherever it is defined it is True.
    This test exists to make that a stated property rather than a surprise --
    if someone redefines survival so this test fails, that is a
    pre-registration change and must be made deliberately, in config.
    """
    labs, fr, _, _, e, n = _fixture_lineage()
    l0 = np.zeros(len(labs))          # every object near side at lon ~0
    for pol in T.POLICIES:
        s = T.summarise(T.assign_tracks(n, e, pol), e, policy=pol, frames=fr,
                        l0_deg=l0, half_angle_deg=90.0)
        had = s[s["n_far_side_transits"] > 0]
        assert bool(had["survived_transit"].all()), (
            "a transit that did not survive cannot exist under this "
            "definition; if it can now, the definition changed")


def test_crossings_count_entries_and_returns_separately():
    """The material W10 needs: a far-side excursion has two ends, not one."""
    assert T._crossings(np.array([True, False, True])) == (1, 1)
    assert T._crossings(np.array([True, False])) == (1, 0), (
        "a track that goes far and stops has an entry and NO return -- that "
        "asymmetry is the only place a failure can show up at all")
    assert T._crossings(np.array([False, True])) == (0, 1)
    assert T._crossings(np.array([True, True, True])) == (0, 0)


def test_near_side_uses_lon_delta_so_the_seam_is_not_special():
    labs, fr, _, _, e, n = _fixture_lineage()
    nn = T.assign_tracks(n, e, "strict")
    # L0 = 1 deg puts the seam object (lon ~2) firmly on the near side.
    s = T.summarise(nn, e, policy="strict", frames=fr,
                    l0_deg=np.full(len(labs), 1.0))
    seam = s[(s.lon_first > 350) | (s.lon_first < 10)]
    assert len(seam) == 1
    assert int(seam.iloc[0]["n_far_side_nodes"]) == 0


# ------------------------------------------------------------------- drift
def test_unwrap_survives_a_seam_crossing_where_raw_differencing_does_not():
    t = np.arange(0, 30, 0.5)
    lon = (2.0 - 1.0 * t) % 360.0
    assert drift.fit_drift(t, lon)["drift_deg_per_day"] == pytest.approx(-1.0)
    assert np.polyfit(t, lon, 1)[0] > 0, (
        "the naive fit must get this WRONG, or the test proves nothing")


def test_a_drift_fit_carries_an_error_bar_only_when_it_can():
    assert np.isnan(drift.fit_drift([0.0, 0.5], [10.0, 10.1])["drift_err"])
    assert np.isfinite(drift.fit_drift([0.0, 0.5, 1.0, 1.5],
                                       [10.0, 10.1, 10.3, 10.4])["drift_err"])


def test_the_sunspot_versus_plage_separation_is_equatorial():
    """The number the W5 report must quote, pinned so it cannot drift."""
    eq = abs(float(rotation.carrington_drift(0.0, "allen"))
             - float(rotation.carrington_drift(0.0, "howard")))
    mid = abs(float(rotation.carrington_drift(30.0, "allen"))
              - float(rotation.carrington_drift(30.0, "howard")))
    assert eq == pytest.approx(0.114, abs=0.002)
    assert mid < 0.02
    assert eq > 5 * mid


# ------------------------------------------------------------------ schema
def _two_policy_table(**over):
    base = dict(detector="baseline", rung=1.9, min_area_deg2=15.0,
                eps_split="parity", rotation_law="howard", max_gap_frames=2,
                role="product", primary=True)
    base.update(over)
    df = pd.DataFrame({"track_id": [0, 1], "n_nodes": [3, 4],
                       "lifetime_days": [1.0, 1.5]})
    a = track_schema.stamp(df, policy="strict", **base)
    b = track_schema.stamp(df, policy="dominant_parent",
                           **{**base, "primary": False})
    return pd.concat([a, b], ignore_index=True)


def _validate(df, **over):
    kw = dict(required=("track_id", "n_nodes", "lifetime_days"),
              primary_key={"detector": "baseline", "rung": 1.9,
                           "min_area_deg2": 15.0, "policy": "strict"},
              licensed_cells=[(1.9, 15.0)], promoted_cells=[(3.0, 15.0)],
              policies=("strict", "dominant_parent"))
    kw.update(over)
    track_schema.validate(df, **kw)


def test_a_valid_track_table_passes():
    _validate(_two_policy_table())


def test_two_primary_track_sets_are_refused():
    df = _two_policy_table()
    df.loc[df.index[-1], "primary"] = True
    with pytest.raises(ValueError, match="exactly one track set"):
        _validate(df)


def test_a_diagnostic_may_never_be_primary():
    df = _two_policy_table(role="diagnostic")
    with pytest.raises(ValueError, match="diagnostic track set is marked primary"):
        _validate(df)


def test_one_identity_policy_alone_is_refused():
    df = _two_policy_table()
    with pytest.raises(ValueError, match="must be quotable under both"):
        _validate(df[df.policy == "strict"])


def test_a_cell_the_detector_does_not_license_is_refused():
    df = _two_policy_table()
    with pytest.raises(ValueError, match="does not license"):
        _validate(df, licensed_cells=[(2.2, 15.0)],
                  primary_key={"detector": "baseline"})


# ------------------------------------------------------- pre-registration
def test_the_tracker_block_is_pre_registered_and_complete():
    for key in ("rule", "overlap_measure", "predict_for", "rotation_law",
                "max_gap_frames", "gap_ladder", "merge_split_min_fraction",
                "identity_policy", "identity_alternate",
                "near_side_half_angle_deg", "drift", "drift_policy"):
        assert key in TRKR, key
    assert TRKR["max_gap_frames"] in TRKR["gap_ladder"]
    assert TRKR["identity_policy"] != TRKR["identity_alternate"]
    assert TRKR["drift"] == "measured_and_reported_never_fed_back"


@pytest.mark.parametrize("patch,match", [
    ({"rule": "nearest_centroid"}, "mutual_max_overlap"),
    ({"overlap_measure": "pixels"}, "cos_lat_area_deg2"),
    ({"predict_for": "everything"}, "gap_closing_only"),
    ({"rotation_law": "newton"}, "not in"),
    ({"max_gap_frames": 3}, "not in gap_ladder"),
    ({"identity_alternate": "strict"}, "must differ"),
    ({"drift": "fitted"}, "measured_and_reported_never_fed_back"),
    ({"merge_split_min_fraction": 0.0}, "must lie in"),
    ({"near_side_half_angle_deg": 120.0}, "must lie in"),
])
def test_the_validator_refuses_a_broken_tracker_block(tmp_path, patch, match):
    from stereo_butterflai.config import load_config as lc
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    raw["preregistered"]["tracker"].update(patch)
    p = tmp_path / "project.yaml"
    p.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match=match):
        lc(p)


def test_track_sections_cover_the_rotation_leaves_the_tracker_reads():
    """The converse of D23: a stage must key on what it READS.

    Until W5 these three leaves were in no section hash at all, which was
    right while nothing read them.  The tracker reads all three.
    """
    for leaf in ("preregistered.rotation_laws",
                 "preregistered.reference_rotation",
                 "preregistered.rotation_frame",
                 "preregistered.tracker", "preregistered.tracking"):
        assert leaf in TRACK_SECTIONS, leaf


def test_changing_the_reference_rotation_restamps_tracks_and_nothing_else():
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    before = {n: section_hash(raw, s) for n, s in
              (("detect", DETECT_SECTIONS), ("upgrade", UPGRADE_SECTIONS),
               ("promotion", PROMOTION_SECTIONS),
               ("photometry", PHOTOMETRY_SECTIONS), ("track", TRACK_SECTIONS))}
    raw["preregistered"]["reference_rotation"] = "snodgrass"
    after = {n: section_hash(raw, s) for n, s in
             (("detect", DETECT_SECTIONS), ("upgrade", UPGRADE_SECTIONS),
              ("promotion", PROMOTION_SECTIONS),
              ("photometry", PHOTOMETRY_SECTIONS), ("track", TRACK_SECTIONS))}
    assert after["track"] != before["track"]
    for k in ("detect", "upgrade", "promotion", "photometry"):
        assert after[k] == before[k], f"editing a W5 constant restamped {k}"


def test_editing_the_tracker_block_does_not_restamp_w4():
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    before = section_hash(raw, DETECT_SECTIONS)
    raw["preregistered"]["tracker"]["max_gap_frames"] = 4
    assert section_hash(raw, DETECT_SECTIONS) == before


# --------------------------------------------------------- W5 source rules
W5_PIPELINES = ("build_label_cube.py", "track_objects.py", "build_tracks.py",
                "measure_track_drift.py", "measure_track_events.py",
                "score_lineage.py", "_w5_common.py")


def test_no_w5_module_hard_codes_a_catalogue_filename():
    """The PI's choice is read from config, never guessed (hard rule, W4 S11)."""
    for name in W5_PIPELINES:
        src = (ROOT / "pipelines" / name).read_text()
        assert "detections_w4" not in src, name


def test_no_w5_module_uses_the_closed_form_l0():
    """D9: its error is a ~1.4 deg ANNUAL oscillation in longitude."""
    files = [ROOT / "pipelines" / n for n in W5_PIPELINES]
    files += list((ROOT / "stereo_butterflai" / "track").glob("*.py"))
    for f in files:
        # Parsed, not grepped: naming the defect in a docstring is how the
        # rule gets remembered, and must not be what trips the guard.
        for node in ast.walk(ast.parse(f.read_text())):
            if isinstance(node, ast.Attribute):
                assert node.attr != "L0_closed_form", f.name
            if isinstance(node, ast.ImportFrom):
                for alias in node.names:
                    assert alias.name != "L0_closed_form", f.name


def test_w5_never_calls_cpu_count_or_imports_a_gpu_library():
    """Hard rules 4 and 5, parsed rather than grepped.

    The repo-wide guard in `test_photometry.py` greps for the literal text,
    which is why nothing here may spell the banned call out: a guard that
    names what it forbids would trip that guard.
    """
    banned = "cpu" + "_count"
    files = [ROOT / "pipelines" / n for n in W5_PIPELINES]
    files += list((ROOT / "stereo_butterflai" / "track").glob("*.py"))
    for f in files:
        tree = ast.parse(f.read_text())
        for node in ast.walk(tree):
            if isinstance(node, ast.Call):
                fn = node.func
                assert not (isinstance(fn, ast.Attribute) and fn.attr == banned), f.name
                assert not (isinstance(fn, ast.Name) and fn.id == banned), f.name
            if isinstance(node, ast.Import):
                for alias in node.names:
                    assert alias.name.split(".")[0] not in (
                        "cuml", "cupy", "torch", "jax"), f.name
            if isinstance(node, ast.ImportFrom) and node.module:
                assert node.module.split(".")[0] not in (
                    "cuml", "cupy", "torch", "jax"), f.name
