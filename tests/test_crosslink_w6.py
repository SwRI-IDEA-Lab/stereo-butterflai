"""W6: the KMAS cross-link, the recurrence table, the score and the mitigations.

The tests that earn a place here guard a CONCLUSION, not the code's shape.
Three kinds:

* the two defects W6 found -- D29 (a no-group day is written as a zero row at
  the Carrington-fixed origin) and D30 (a Poisson floor does not apply to a
  weighted mean) -- have a test each, so a future edit that reintroduces
  either fails rather than quietly re-publishing a wrong number;
* the rules that stop W6 asserting more than it measured: containment is not
  proximity, purity is concurrency, a recurrence is not a survival statistic,
  and the score never selects;
* the structural separations the project depends on: no EUV input to the KMAS
  repair, no measured rate becoming a predictor, and a config section hash
  that moves only what the edit touches.
"""

from __future__ import annotations

import ast
import pathlib

import numpy as np
import pandas as pd
import pytest
import yaml

from stereo_butterflai import grid
from stereo_butterflai.catalog import recurrence_schema as rs
from stereo_butterflai.config import (CROSSLINK_SECTIONS, DETECT_SECTIONS,
                                      TRACK_SECTIONS, load_config,
                                      section_hash)
from stereo_butterflai.crosslink import kmas_reference as kr
from stereo_butterflai.crosslink import kmas_repair as kp
from stereo_butterflai.crosslink import leakage, link, recurrence
from stereo_butterflai.track import drift_mu

ROOT = pathlib.Path(__file__).resolve().parents[1]
CONFIG_PATH = ROOT / "config" / "project.yaml"
FIXTURE = ROOT / "tests" / "fixtures" / "kmas_2012.csv"

MARKER_SPEC = {
    "no_group_marker": "zero_row_at_origin",
    "marker_fields": ["lat_eq_0", "lon_eq_0", "area_eq_0", "null_group_id"],
    "marker_time_utc": "00:00:00",
}


def _kmas_rows(rows: list[dict]) -> pd.DataFrame:
    df = pd.DataFrame(rows)
    df["t_obs"] = pd.to_datetime(df["t_obs"], utc=True)
    return df


# ------------------------------------------------------- D29: the zero row

def test_a_marker_needs_every_field_at_once():
    """Each field alone is a legitimate measurement; the conjunction is not.

    (0, 0) is a real heliographic coordinate and midnight is a real time.
    What no real group-day is, is all five at once -- which is why the rule
    is a conjunction and not a position test.  This is defect D15's shape in
    a different file: the absence arrived as a plausible value.
    """
    df = _kmas_rows([
        # the marker
        {"t_obs": "2012-03-01 00:00:00", "lat": 0.0, "lon": 0.0,
         "area_corr": 0.0, "group_id": None},
        # a real group that happens to sit at the origin, with area
        {"t_obs": "2012-03-02 08:00:00", "lat": 0.0, "lon": 0.0,
         "area_corr": 140.0, "group_id": "A"},
        # a real group observed at midnight, somewhere else
        {"t_obs": "2012-03-03 00:00:00", "lat": 12.0, "lon": 77.0,
         "area_corr": 90.0, "group_id": "B"},
        # zero area and no id, but a real observing time
        {"t_obs": "2012-03-04 07:30:00", "lat": 0.0, "lon": 0.0,
         "area_corr": 0.0, "group_id": None},
    ])
    got = kp.mark_no_group_rows(df, spec=MARKER_SPEC)["is_no_group_marker"]
    assert list(got) == [True, False, False, False]


def test_a_nan_string_group_id_is_still_an_absent_id():
    """`kmas_reference.load` casts ids to str, so the null arrives as 'nan'."""
    df = _kmas_rows([
        {"t_obs": "2012-03-01 00:00:00", "lat": 0.0, "lon": 0.0,
         "area_corr": 0.0, "group_id": "nan"},
    ])
    assert bool(kp.mark_no_group_rows(df, spec=MARKER_SPEC)
                ["is_no_group_marker"].iloc[0])


def test_no_real_group_day_in_the_fixture_carries_the_marker_signature():
    """The separability claim, checked against real KMAS rather than asserted.

    If a future KMAS release ever observed a group at the origin at exactly
    midnight, the marker rule would start deleting data -- and this is what
    would fail first.
    """
    df = kr.load(FIXTURE)
    marked = kp.mark_no_group_rows(df, spec=MARKER_SPEC)
    real = marked.loc[~marked["is_no_group_marker"]]
    t = pd.to_datetime(real["t_obs"], utc=True).dt.strftime("%H:%M:%S")
    assert (t != "00:00:00").all()


def test_a_no_group_day_flanked_by_groups_is_not_observed():
    """Measured from the Sun, not from the file: groups live days to weeks."""
    days = pd.DataFrame({
        "day": pd.to_datetime(["2012-03-01", "2012-03-02", "2012-03-03",
                               "2012-03-05"], utc=True),
        "n_groups": [5, 0, 4, 0],
        "has_groups": [True, False, True, False],
        "no_group_marker": [False, True, False, True],
    })
    out = kp.classify_no_group_days(days)
    assert list(out["verdict"]) == ["observed", "not_observed", "observed",
                                    "ambiguous"]


# ------------------------------------------------------- D6: the id repair

def test_the_repair_splits_only_across_the_gap_and_names_only_what_it_split():
    d = _kmas_rows([
        {"t_obs": "2012-01-01 08:00:00", "group_id": "X", "lat": 10.0,
         "lon": 20.0, "area_corr": 100.0},
        {"t_obs": "2012-01-05 08:00:00", "group_id": "X", "lat": 10.0,
         "lon": 20.0, "area_corr": 100.0},
        {"t_obs": "2013-01-05 08:00:00", "group_id": "X", "lat": -8.0,
         "lon": 300.0, "area_corr": 60.0},
        {"t_obs": "2012-01-02 08:00:00", "group_id": "Y", "lat": 5.0,
         "lon": 40.0, "area_corr": 30.0},
    ])
    out = kp.repair_ids(d, max_gap_days=27.2753)
    x = out.loc[out["group_id"] == "X"].sort_values("t_obs")
    assert list(x["kmas_uid"]) == ["X#0", "X#0", "X#1"]
    assert bool(x["id_reused"].all())
    y = out.loc[out["group_id"] == "Y"]
    assert list(y["kmas_uid"]) == ["Y"], "an untouched id keeps its name"
    assert not bool(y["id_reused"].any())


def test_the_repair_reads_no_euv_product():
    """Parsed, not promised: nothing in the module can import a detection.

    EUV continuity is the EVIDENCE for a recurrence assertion.  If it also
    decided which KMAS ids to split, the assertion would be partly circular,
    which is why `kmas_id_repair.uses_euv` is validated false -- and why the
    module is checked rather than the flag alone.
    """
    tree = ast.parse((ROOT / "stereo_butterflai" / "crosslink"
                      / "kmas_repair.py").read_text())
    banned = ("detect", "track", "catalog", "photometry", "io")
    for node in ast.walk(tree):
        names = []
        if isinstance(node, ast.Import):
            names = [a.name for a in node.names]
        elif isinstance(node, ast.ImportFrom):
            names = [node.module or ""]
        for n in names:
            for b in banned:
                assert f".{b}" not in n and not n.startswith(b), \
                    f"kmas_repair imports {n!r}"


def test_the_gap_constant_sits_strictly_inside_the_measured_band():
    cfg = load_config()
    rep = cfg.preregistered.crosslink["kmas_id_repair"]
    df = kr.load(FIXTURE)
    sep = kp.gap_separation(kp.mark_no_group_rows(df, spec=MARKER_SPEC))
    # The fixture is one year, so its band is narrower than the window's --
    # what must hold either way is that the constant separates rather than
    # cuts: no observed gap may sit near it.
    assert sep["largest_run_gap_days"] < float(rep["max_gap_days"])


# ------------------------------------------------- containment, not radius

def _one_object(lon_lo: int, lon_hi: int, lat_lo: int, lat_hi: int):
    lab = np.zeros((grid.WORKING_NLAT, grid.WORKING_NLON), dtype=np.int32)
    lab[lat_lo:lat_hi, lon_lo:lon_hi] = 1
    return lab


def test_a_group_one_cell_outside_the_footprint_is_not_recovered():
    """No radius, no nearest-object fallback.  The W4 rule, unchanged."""
    i0, i1 = grid.lon_index(100.0), grid.lon_index(110.0)
    j0, j1 = grid.lat_index(-5.0), grid.lat_index(5.0)
    lab = _one_object(i0, i1, j0, j1)
    sub = pd.DataFrame({"lon": [105.0, 112.0], "lat": [0.0, 0.0]})
    out = link.link_frame_labels(lab, sub)
    assert list(out["recovered"]) == [True, False]


def test_object_area_is_cos_lat_weighted_not_a_pixel_count():
    """A cell at |lat| 50 covers 0.64 of an equatorial one (hard rule: areas
    are the measure the tracker associates on)."""
    i0, i1 = grid.lon_index(100.0), grid.lon_index(110.0)
    eq = _one_object(i0, i1, grid.lat_index(-2.0), grid.lat_index(2.0))
    hi = _one_object(i0, i1, grid.lat_index(48.0), grid.lat_index(52.0))
    a_eq = link.link_frame_labels(
        eq, pd.DataFrame({"lon": [105.0], "lat": [0.0]}))["object_area_deg2"]
    a_hi = link.link_frame_labels(
        hi, pd.DataFrame({"lon": [105.0], "lat": [50.0]}))["object_area_deg2"]
    assert float(a_hi.iloc[0]) < float(a_eq.iloc[0])


def test_a_group_at_the_wrap_lands_in_the_object_that_straddles_it():
    """4.09% of W4's objects straddle Carrington 0/360 (D12)."""
    lab = np.zeros((grid.WORKING_NLAT, grid.WORKING_NLON), dtype=np.int32)
    j0, j1 = grid.lat_index(-5.0), grid.lat_index(5.0)
    lab[j0:j1, grid.lon_index(355.0):] = 1
    lab[j0:j1, :grid.lon_index(5.0)] = 1
    sub = pd.DataFrame({"lon": [358.0, 2.0, 10.0], "lat": [0.0, 0.0, 0.0]})
    out = link.link_frame_labels(lab, sub)
    assert list(out["recovered"]) == [True, True, False]
    assert int(out["groups_in_object"].iloc[0]) == 2


def test_assignment_takes_the_nearest_frame_and_drops_what_is_outside():
    frames = pd.DataFrame({
        "frame_index": [10, 11, 12],
        "t_obs": pd.to_datetime(["2012-01-01 00:00:00", "2012-01-01 12:00:00",
                                 "2012-01-02 00:00:00"], utc=True)})
    kmas = _kmas_rows([
        {"t_obs": "2012-01-01 11:00:00", "group_id": "A"},
        {"t_obs": "2012-06-01 11:00:00", "group_id": "B"},
    ])
    out = link.assign_to_frames(kmas, frames, window_h=12.0)
    assert list(out["frame_index"]) == [11]
    assert out.attrs["unbenchmarkable_group_days"] == 1


# --------------------------------------------------- purity and recurrence

def test_purity_is_concurrency_not_a_lifetime_total():
    """The distinction the whole published subset rests on.

    A track that holds one group, loses it and picks up another a rotation
    later IS the recurrence being asserted and must score 1.  A track holding
    two at the same epoch is a blended envelope and must score 2.  Measuring
    distinct identities over the life instead would score both 2 and publish
    nothing.
    """
    seq = pd.DataFrame({
        "track_id_strict": [1, 1, 2, 2],
        "pos": [0, 60, 0, 0],
        "kmas_uid": ["A", "B", "C", "D"]})
    pur = recurrence.track_purity(seq, track_col="track_id_strict")
    assert int(pur.loc[1]) == 1
    assert int(pur.loc[2]) == 2


def _links_for(pos_a: int, pos_b: int) -> pd.DataFrame:
    t0 = pd.Timestamp("2012-01-01", tz="UTC")
    return pd.DataFrame({
        "track_id_strict": [1, 1],
        "pos": [pos_a, pos_b],
        "t_obs": [t0 + pd.Timedelta(hours=12 * pos_a),
                  t0 + pd.Timedelta(hours=12 * pos_b)],
        "kmas_uid": ["A", "B"], "group_id": ["A", "B"],
        "id_reused": [False, False], "recovered": [True, True]})


def test_a_pair_inside_one_rotation_is_not_a_recurrence():
    nodes = pd.DataFrame({"track_id_strict": [1], "pos": [0],
                          "near_side": [True], "in_merge": [False],
                          "in_split": [False]})
    close = recurrence.assert_links(_links_for(0, 20), nodes, policy="strict",
                                    min_rotations_apart=1)
    far = recurrence.assert_links(_links_for(0, 80), nodes, policy="strict",
                                  min_rotations_apart=1)
    assert len(close) == 0, "20 half-days is under one rotation"
    assert len(far) == 1
    assert float(far["rotations_apart"].iloc[0]) >= 1.0


def test_recurrence_keeps_the_unclean_rows_and_marks_them():
    """Purity is a COLUMN, never a cut (PI decision Q1)."""
    nodes = pd.DataFrame({"track_id_strict": [1], "pos": [0],
                          "near_side": [True], "in_merge": [False],
                          "in_split": [False]})
    lk = _links_for(0, 80)
    blended = pd.concat([lk, lk.assign(pos=0, kmas_uid="C", group_id="C")],
                        ignore_index=True)
    out = recurrence.assert_links(blended, nodes, policy="strict",
                                  min_rotations_apart=1)
    assert len(out) > 0
    assert not bool(out["clean"].all()), "a blended track must survive, flagged"
    assert (out["purity"] >= 2).any()


# ---------------------------------------------- the schema's four refusals

def _good_table() -> pd.DataFrame:
    return pd.DataFrame({
        "set_tag": ["s", "s"], "detector": ["baseline"] * 2,
        "rung": [1.9, 1.9], "min_area_deg2": [15.0, 15.0],
        "policy": ["strict", "dominant_parent"],
        "uid_a": ["A", "A"], "uid_b": ["B", "B"], "track_id": [1, 1],
        "purity": [1, 3], "clean": [True, False],
        "rotations_apart": [1.4, 1.4], "either_id_reused": [False, False]})


def test_the_schema_refuses_a_survival_column():
    """D26, in the third of the three places it is written down."""
    bad = _good_table().assign(survived=[True, True])
    with pytest.raises(ValueError, match="survival"):
        rs.validate(bad, policies=("strict", "dominant_parent"),
                    min_rotations_apart=1, keep_full_table=True)


def test_the_schema_refuses_one_policy_alone():
    bad = _good_table().iloc[:1]
    with pytest.raises(ValueError, match="policies"):
        rs.validate(bad, policies=("strict", "dominant_parent"),
                    min_rotations_apart=1, keep_full_table=True)


def test_the_schema_refuses_clean_disagreeing_with_purity():
    bad = _good_table().assign(clean=[False, True])
    with pytest.raises(ValueError, match="clean"):
        rs.validate(bad, policies=("strict", "dominant_parent"),
                    min_rotations_apart=1, keep_full_table=True)


def test_the_schema_refuses_a_table_whose_unclean_rows_were_dropped():
    bad = _good_table().assign(purity=[1, 1], clean=[True, True])
    with pytest.raises(ValueError, match="every row is clean"):
        rs.validate(bad, policies=("strict", "dominant_parent"),
                    min_rotations_apart=1, keep_full_table=True)


def test_an_empty_recurrence_table_is_allowed():
    """48 rotations is thin.  A small population is a RESULT, not a bug."""
    rs.validate(_good_table().iloc[:0],
                policies=("strict", "dominant_parent"),
                min_rotations_apart=1, keep_full_table=True)


def test_the_schema_refuses_a_pair_closer_than_the_minimum():
    bad = _good_table().assign(rotations_apart=[0.4, 0.4])
    with pytest.raises(ValueError, match="rotations"):
        rs.validate(bad, policies=("strict", "dominant_parent"),
                    min_rotations_apart=1, keep_full_table=True)


# --------------------------------------------------------- D30: the null

def test_the_leakage_statistic_carries_no_poisson_floor():
    """Defect D30: sqrt(N/n_bins) is the sd of a COUNT.

    The bin value here is a mean probability of order 0.1, so the Poisson
    floor returned 0.015 sigma for a 7% modulation -- a reassuring number
    with no content.  Significance comes from a shuffle null instead.
    """
    assert "sigma_poisson" not in leakage.LEAKAGE_COLUMNS
    assert "sigma_shuffle" in leakage.LEAKAGE_COLUMNS
    rng = np.random.default_rng(0)
    n = 4000
    lon = rng.uniform(0, 360, n)
    l0 = rng.uniform(0, 360, n)
    rot = rng.integers(0, 40, n)
    st, _ = leakage.leakage_profile(rng.uniform(0, 1, n), lon, l0, rot,
                                    n_shuffle=60)
    assert "sigma_poisson" not in st
    assert abs(st["sigma_shuffle"]) < 4.0, "a flat score must not be a detection"


def test_the_shuffle_null_detects_an_injected_three_lobed_score():
    rng = np.random.default_rng(1)
    n = 6000
    lon = rng.uniform(0, 360, n)
    l0 = rng.uniform(0, 360, n)
    rel = np.mod(lon - l0, 360.0)
    rot = rng.integers(0, 40, n)
    val = 0.3 * (1 + 0.5 * np.cos(np.deg2rad(3 * rel)))
    st, _ = leakage.leakage_profile(val, lon, l0, rot, n_shuffle=60)
    assert st["sigma_shuffle"] > 5.0
    assert st["frac_m"] > 0.3


def test_residualising_on_mu_removes_a_pure_mu_trend():
    mu = np.repeat(np.linspace(0.05, 0.95, 10), 50)
    score = 0.2 + 0.6 * mu
    bins = np.linspace(0.0, 1.0, 11)
    out = leakage.residualise_on_mu(score, mu, bins=bins)
    assert np.nanmax(np.abs(out)) < 1e-9


# ------------------------------------------- the drift systematic, removed

def test_the_mu_correction_removes_an_injected_emission_angle_trend():
    rng = np.random.default_rng(2)
    n = 4000
    lat = rng.uniform(-40, 40, n)
    mu = rng.uniform(0.1, 1.0, n)
    from stereo_butterflai.track import rotation as rot
    truth = rot.carrington_drift(lat, rot.tracker_law())
    injected = -1.2 * (1.0 - mu)
    d = pd.DataFrame({"mean_lat": lat, "mean_mu": mu,
                      "drift_deg_per_day": truth + injected
                      + rng.normal(0, 0.05, n)})
    bins = np.linspace(0.0, 1.0, 11)
    corr = drift_mu.fit_mu_residual(d, bins=bins)
    out = drift_mu.apply_mu_correction(d, corr)
    before = float(np.abs(d["drift_deg_per_day"] - truth).median())
    after = float(np.abs(out["drift_deg_per_day_corrected"] - truth).median())
    assert after < 0.2 * before
    assert bool(out["mu_corrected"].all())


def test_a_track_in_an_unmeasured_mu_bin_keeps_its_raw_drift():
    """Dropping it would make the corrected profile a different population."""
    d = pd.DataFrame({"mean_lat": [0.0, 0.0], "mean_mu": [0.95, 0.05],
                      "drift_deg_per_day": [1.0, 2.0]})
    corr = pd.DataFrame({"mu_lo": [0.9], "mu_hi": [1.0], "mu_mid": [0.95],
                         "n_tracks": [1], "residual_median": [0.5],
                         "residual_mad": [0.0], "residual_err": [np.nan]})
    out = drift_mu.apply_mu_correction(d, corr)
    assert list(out["mu_corrected"]) == [True, False]
    assert float(out["drift_deg_per_day_corrected"].iloc[1]) == 2.0


def test_allen_is_not_recorded_as_a_sunspot_law():
    """Defect D24, carried forward so W10 cannot inherit the mistake."""
    sep = drift_mu.separation_context()
    assert not bool(sep["allen_is_a_sunspot_law"].any())


def test_the_measured_rate_never_becomes_a_predictor():
    """Hard rules 7 and 15, extended to W6's new module, parsed not promised."""
    src = (ROOT / "stereo_butterflai" / "track" / "rotation.py").read_text()
    tree = ast.parse(src)
    for node in ast.walk(tree):
        mods = []
        if isinstance(node, ast.Import):
            mods = [a.name for a in node.names]
        elif isinstance(node, ast.ImportFrom):
            mods = [node.module or ""] + [a.name for a in node.names]
        for m in mods:
            assert "drift" not in m, f"rotation.py imports {m!r}"


# ------------------------------------------------------ the config hashes

def test_editing_a_crosslink_rule_restamps_w6_and_nothing_earlier():
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    before = {"detect": section_hash(raw, DETECT_SECTIONS),
              "track": section_hash(raw, TRACK_SECTIONS),
              "crosslink": section_hash(raw, CROSSLINK_SECTIONS)}
    raw["preregistered"]["crosslink"]["leakage"]["lon_bins"] = 72
    after = {"detect": section_hash(raw, DETECT_SECTIONS),
             "track": section_hash(raw, TRACK_SECTIONS),
             "crosslink": section_hash(raw, CROSSLINK_SECTIONS)}
    assert after["crosslink"] != before["crosslink"]
    assert after["track"] == before["track"]
    assert after["detect"] == before["detect"]


def test_re_deciding_what_w5_tracks_does_restamp_w6():
    """The converse of D23: W6 reads the tracks, so it must go stale with them."""
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    before = section_hash(raw, CROSSLINK_SECTIONS)
    raw["preregistered"]["tracking"]["rung"] = 2.2
    assert section_hash(raw, CROSSLINK_SECTIONS) != before


# -------------------------------------------------- the four may-not flags

@pytest.mark.parametrize("path,value,match", [
    (("may_select",), True, "may_select must be false"),
    (("score", "may_select"), True, "score.may_select must be false"),
    (("leakage", "decides"), True, "leakage.decides must be false"),
    (("kmas_id_repair", "uses_euv"), True, "uses_euv must be"),
    (("recurrence", "is_survival_statistic"), True, "is_survival_statistic"),
    (("drift_mu", "publishes_rotation_rate"), True, "publishes_rotation_rate"),
    (("drift_mu", "compares_spot_vs_plage"), True, "compares_spot_vs_plage"),
    (("kmas_id_repair", "max_gap_days"), 400.0, "empty band"),
    (("match_rule",), "nearest_object", "match_rule"),
])
def test_the_config_refuses_a_rule_w6_may_not_follow(tmp_path, path, value,
                                                     match):
    from stereo_butterflai.config import load_config as lc
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    node = raw["preregistered"]["crosslink"]
    for k in path[:-1]:
        node = node[k]
    node[path[-1]] = value
    p = tmp_path / "project.yaml"
    p.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match=match):
        lc(p)


def test_both_near_side_definitions_must_agree():
    """Two near-side definitions in one project is defect D22's shape."""
    cfg = load_config()
    assert (float(cfg.preregistered.crosslink["near_side_half_angle_deg"])
            == float(cfg.preregistered.tracker["near_side_half_angle_deg"]))


# ----------------------------------------------------- the W6 source rules

W6_MODULES = [
    ROOT / "stereo_butterflai" / "crosslink" / n
    for n in ("kmas_repair.py", "link.py", "recurrence.py", "score.py",
              "leakage.py")
] + [ROOT / "stereo_butterflai" / "track" / "drift_mu.py",
     ROOT / "stereo_butterflai" / "catalog" / "recurrence_schema.py"]

W6_PIPELINES = [
    ROOT / "pipelines" / n
    for n in ("_w6_common.py", "repair_kmas.py", "crosslink_tracks.py",
              "build_recurrence_table.py", "fit_sunspot_score.py",
              "test_score_leakage.py", "correct_drift_mu.py",
              "make_w6_figures.py", "verify_w6.py", "w6_report_numbers.py")
]


def test_no_w6_source_calls_the_core_count_or_imports_a_gpu_library():
    for f in W6_MODULES + W6_PIPELINES:
        src = f.read_text()
        assert "cpu_count()" not in src, f
        for lib in ("cuml", "cupy", "torch", "jax"):
            assert f"import {lib}" not in src, f"{f} imports {lib}"


def test_no_w6_module_reads_the_kmas_distance_column():
    """`dist_center` is KMAS's own heliocentric distance and is NOT ours.

    PARSED, not grepped: every W6 module that names it does so in a comment
    saying never to use it, which a substring scan cannot tell from a use.
    Carrington longitude comes from `grid.L0` and SPICE and nowhere else
    (hard rule 11).
    """
    for f in W6_MODULES + W6_PIPELINES:
        tree = ast.parse(f.read_text())
        for node in ast.walk(tree):
            if isinstance(node, ast.Attribute) and node.attr == "dist_center":
                raise AssertionError(f"{f} reads dist_center")
            if (isinstance(node, ast.Subscript)
                    and isinstance(node.slice, ast.Constant)
                    and node.slice.value == "dist_center"):
                raise AssertionError(f"{f} reads dist_center")


def test_no_w6_pipeline_hard_codes_a_catalogue_filename():
    """W5's rule, inherited: the PI's choice lives in `preregistered.tracking`."""
    for f in W6_PIPELINES:
        src = f.read_text()
        assert "detections_w4_parity.parquet" not in src, f
        assert "detections_w4_adaptive_parity.parquet" not in src, f


def test_a_clean_table_is_counted_in_PAIRS_not_in_rows():
    """The headline must deduplicate across track sets.

    The 18 track sets are 18 overlapping views of the same Sun, so the same
    pair of sunspot groups appears in several of them.  Summing rows over the
    sets inflates the product by about threefold and reads as a count of
    physical recurrences, which it is not: in the real table 131 rows are 41
    distinct pairs, and 5 at the product set.  There is no code path to break
    here -- what this pins is the ARITHMETIC a reader must do, so the report
    and `verify_w6.py` cannot quietly drift back to the row count.
    """
    rows = pd.DataFrame({
        "set_tag": ["a", "b", "c", "a"],
        "policy": ["strict"] * 3 + ["dominant_parent"],
        "uid_a": ["A", "A", "A", "X"],
        "uid_b": ["B", "B", "B", "Y"],
        "clean": [True] * 4})
    pairs = rows[["uid_a", "uid_b"]].drop_duplicates()
    assert len(rows) == 4 and len(pairs) == 2
    at_product = rows.loc[rows["set_tag"] == "a"]
    assert len(at_product[["uid_a", "uid_b"]].drop_duplicates()) == 2
    groups = set(rows["uid_a"]) | set(rows["uid_b"])
    assert len(groups) == 4, "a pair contributes two groups, not one"
