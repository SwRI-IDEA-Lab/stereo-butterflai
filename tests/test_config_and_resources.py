"""Config validation, pre-registration, provenance, and the shared-machine caps."""

from __future__ import annotations

import os

import pytest
import yaml

from stereo_butterflai import resources
from stereo_butterflai.config import CONFIG_PATH, config_hash, load_config


# ------------------------------------------------------------------ config

def test_loads_and_science_window_is_the_zero_gap_era():
    c = load_config()
    s = c.era["science"]
    # The end is 2014-08-18, not the 2014-09-30 W0 carried from the PNG-era
    # coverage measurement: the FITS archive has NO files between 2014-08-18
    # and 2015-11-03.  Measured from the archive listing in W1 (defect D13).
    assert (s.start.isoformat(), s.end.isoformat()) == ("2011-02-01", "2014-08-18")
    assert s.longitude_gap == 0.0 and not s.requires_mask
    # Every other era needs a coverage mask.
    for name in ("ramp_in", "two_observer"):
        assert c.era[name].requires_mask, name


def test_header_wcs_is_never_trusted():
    assert load_config().grid["trust_header_wcs"] is False


def test_rejects_a_config_that_trusts_the_wcs(tmp_path):
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    raw["grid"]["trust_header_wcs"] = True
    p = tmp_path / "bad.yaml"
    p.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match="trust_header_wcs"):
        load_config(p, reload=True)


def test_rejects_a_config_that_breaches_the_shared_machine_cap(tmp_path):
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    raw["resources"]["max_workers"] = 64
    p = tmp_path / "greedy.yaml"
    p.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match="shared-machine cap"):
        load_config(p, reload=True)


def test_rejects_a_config_that_takes_more_than_half_the_memory(tmp_path):
    from stereo_butterflai.config import _machine_memory_gb
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    raw["resources"]["max_memory_gb"] = _machine_memory_gb() * 0.6
    p = tmp_path / "greedy_mem.yaml"
    p.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match="50%"):
        load_config(p, reload=True)


def test_rejects_a_config_that_asks_for_more_than_two_gpus(tmp_path):
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    raw["resources"]["max_gpus"] = 3
    p = tmp_path / "gpus.yaml"
    p.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match="max_gpus"):
        load_config(p, reload=True)


def test_editing_the_resource_caps_restamps_nothing(tmp_path):
    """The first edit to a config block that NO stage reads.

    Hard rule 12 bought exactly this: the whole-file hash is the provenance
    record and must change, while every stage's section hash must not -- or a
    budget change would declare 2928 ingested frames and a 3.6-year gate stale.
    """
    from stereo_butterflai.config import (config_hash, section_hash,
                                          INGEST_SECTIONS, GEOMETRY_SECTIONS,
                                          PHOTOMETRY_SECTIONS,
                                          PHOTOMETRY_Q_SECTIONS)
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    after = yaml.safe_load(CONFIG_PATH.read_text())
    after["resources"]["max_workers"] = 16
    after["resources"]["nice"] = 19

    assert config_hash(raw) != config_hash(after), (
        "the whole-file hash is the provenance record and must notice")
    for name, sections in (("ingest", INGEST_SECTIONS),
                           ("geometry", GEOMETRY_SECTIONS),
                           ("photometry", PHOTOMETRY_SECTIONS),
                           ("photometry_q", PHOTOMETRY_Q_SECTIONS)):
        assert section_hash(raw, sections) == section_hash(after, sections), (
            f"a resources edit restamped the {name} products")
    assert not any(s.split(".")[0] == "resources"
                   for s in INGEST_SECTIONS + GEOMETRY_SECTIONS
                   + PHOTOMETRY_SECTIONS + PHOTOMETRY_Q_SECTIONS)


def test_rejects_a_config_that_turns_on_the_gpu(tmp_path):
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    raw["resources"]["use_gpu"] = True
    p = tmp_path / "gpu.yaml"
    p.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match="use_gpu"):
        load_config(p, reload=True)


def test_data_paths_resolve_onto_d0_not_home():
    """/home has <10 GB free.  Data must never land there."""
    c = load_config()
    for key in ("raw_fits", "cubes", "catalog"):
        p = str(c.path(key))
        assert not p.startswith("/home/"), (key, p)
        assert p.startswith("/d0/"), (key, p)


def test_data_root_env_override(monkeypatch, tmp_path):
    monkeypatch.setenv("STEREO_BFLY_DATA", str(tmp_path))
    assert str(load_config().path("cubes")).startswith(str(tmp_path))


# ---------------------------------------------------------- pre-registration

def test_preregistered_ladder_matches_the_measured_values():
    p = load_config().preregistered
    assert p.threshold_ladder == (1.6, 1.9, 2.2)
    assert p.min_area_deg2 == (4.0, 15.0)


def test_rotation_laws_are_preregistered_and_plural():
    """Used for PREDICTION in the tracker only -- never fitted to these data."""
    p = load_config().preregistered
    assert len(p.rotation_laws) >= 3, "W5 must report sensitivity across >=3 laws"
    assert p.reference_rotation in p.rotation_laws


def test_rotation_coefficients_come_from_sunpy_not_from_memory():
    """Pins the deg/day values so a sunpy change is caught, with no transcription."""
    import astropy.units as u
    from sunpy.sun.models import differential_rotation as dr

    expected = {"howard": 14.3263, "snodgrass": 14.1135,
                "allen": 14.4400, "rigid": 14.1844}
    for name in load_config().preregistered.rotation_laws:
        got = dr(1 * u.day, 0 * u.deg, model=name).to_value(u.deg)
        assert got == pytest.approx(expected[name], abs=1e-3), name


def test_config_hash_changes_when_prereg_changes(tmp_path):
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    before = config_hash(raw)
    raw["preregistered"]["threshold_ladder"] = [1.6, 1.9, 2.2, 2.5]
    assert config_hash(raw) != before


def test_config_hash_is_insensitive_to_key_order():
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    shuffled = dict(reversed(list(raw.items())))
    assert config_hash(raw) == config_hash(shuffled)


# -------------------------------------------------------------- resources

def test_worker_count_respects_the_fifty_percent_cap():
    """PI instruction, W4: 50% of CPU, tightened from the 2/3 used through W3b."""
    n = resources.worker_count()
    cores = len(os.sched_getaffinity(0))
    assert 1 <= n <= load_config().resources.max_workers
    assert n <= cores
    assert n <= cores // 2, f"{n} workers is more than half of {cores} cores"


def test_memory_cap_respects_the_fifty_percent_cap():
    from stereo_butterflai.config import _machine_memory_gb
    cap, total = resources.memory_cap_gb(), _machine_memory_gb()
    assert 0 < cap <= total / 2, f"{cap} GB is more than half of {total:.0f} GB"


def test_a_recorded_gpu_ceiling_is_not_a_permission():
    """max_gpus records the PI's ceiling; use_gpu is what decides anything."""
    assert resources.max_gpus() == 2
    assert resources.use_gpu() is False


def test_worker_count_honours_a_smaller_request():
    assert resources.worker_count(4) == 4
    assert resources.worker_count(10_000) == resources.worker_count()


def test_thread_env_bounds_every_blas_backend():
    """Pool size alone bounds nothing: BLAS threads multiply inside each worker."""
    env = resources.thread_env(1)
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        assert env[var] == "1", var


def test_memory_guard_refuses_a_breach():
    with pytest.raises(MemoryError, match="configured cap"):
        with resources.memory_guard(resources.memory_cap_gb() + 1):
            pass
    with resources.memory_guard(0.5):
        pass


def test_gpu_is_off():
    assert resources.use_gpu() is False


def test_budget_line_is_printable():
    line = resources.budget_line()
    assert "workers=" in line and "gpu=off" in line
    assert "ceiling 2" in line


# -------------------------------------------------------------- provenance

def test_manifest_roundtrip(tmp_path):
    from stereo_butterflai.provenance import build_manifest, read_manifest, write_manifest
    m = build_manifest(step="W0", outputs=[tmp_path / "x.zarr"], params={"k": 1})
    p = write_manifest(tmp_path / "x.manifest.json", m)
    back = read_manifest(p)
    assert back["step"] == "W0"
    assert back["config_hash"] == m["config_hash"]
    assert back["preregistered"]["threshold_ladder"] == [1.6, 1.9, 2.2]
    assert "commit" in back["git"]


# --------------------------------------------------------------- W3b guards
#
# The second attempt at the gate is a second look at the same data by someone
# who has already seen the first answer.  Its guards are pre-registered in
# config, so config is where they must be enforced -- a guard that can be
# switched off by editing one string is not a guard.


def test_rejects_full_quantile_mapping_as_the_second_attempt_model(tmp_path):
    """The one model that would pass the gate by construction is refused.

    Quantile mapping forces the pixel distribution to be identical at every
    mu, which makes the threshold-crossing rate mu-independent by
    construction -- the gate would then measure nothing.  Only the minimal
    AFT-per-quantile extension is pre-registered.
    """
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    raw["preregistered"]["second_attempt"]["model"] = "quantile_mapping"
    p = tmp_path / "circular.yaml"
    p.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match="by construction"):
        load_config(p, reload=True)


def test_rejects_a_second_attempt_with_no_signal_recovery_floor(tmp_path):
    """Passing the gate is only half the criterion; the other half is binding."""
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    del raw["preregistered"]["second_attempt"]["signal_recovery_min"]
    p = tmp_path / "half.yaml"
    p.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match="signal_recovery_min"):
        load_config(p, reload=True)

    raw = yaml.safe_load(CONFIG_PATH.read_text())
    raw["preregistered"]["second_attempt"]["signal_recovery_min"] = 0.0
    p = tmp_path / "zero.yaml"
    p.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match="signal_recovery_min"):
        load_config(p, reload=True)


def test_the_second_attempt_did_not_move_the_gate_threshold():
    """gate_max_sigma must be what the FIRST attempt committed: 1.0.

    The cheapest way to pass a failed gate is to move it.  This pins it.
    """
    assert load_config().preregistered.gate_max_sigma == 1.0


def test_adding_the_second_attempt_block_did_not_restamp_W3(tmp_path):
    """preregistered: is a block every workstream adds to (hard rule 12).

    PHOTOMETRY_SECTIONS must name LEAVES, so that registering W3b's constants
    cannot declare the W3 cube, epsilon or gate stale.  This is the property
    that let W3b be pre-registered at all without re-running 93 minutes of gate.
    """
    from stereo_butterflai.config import (PHOTOMETRY_Q_SECTIONS,
                                          PHOTOMETRY_SECTIONS, section_hash)
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    before = section_hash(raw, PHOTOMETRY_SECTIONS)

    raw["preregistered"]["second_attempt"]["signal_recovery_min"] = 0.9
    raw["preregistered"]["a_future_workstream_constant"] = 17
    after = section_hash(raw, PHOTOMETRY_SECTIONS)
    assert before == after, "a preregistered edit restamped W3's products"

    # ...but W3b's own key DOES move, because it reads that block.
    assert (section_hash(raw, PHOTOMETRY_Q_SECTIONS)
            != section_hash(yaml.safe_load(CONFIG_PATH.read_text()),
                            PHOTOMETRY_Q_SECTIONS))


# ---------------------------------------------- W4 detection pre-registration

def _w4_raw():
    return yaml.safe_load(CONFIG_PATH.read_text())


def _w4_write(tmp_path, raw, name):
    p = tmp_path / name
    p.write_text(yaml.safe_dump(raw))
    return p


def test_the_restricted_ladder_is_the_whole_grid(tmp_path):
    """Licensed + excluded must cover every cell, so none goes un-reported."""
    from stereo_butterflai.config import load_config
    d = load_config().preregistered.detection
    lic = {tuple(c) for c in d["licensed_cells"]}
    exc = {tuple(c) for c in d["excluded_cells"]}
    assert lic == {(1.6, 15), (1.9, 4), (1.9, 15), (2.2, 4), (2.2, 15)}
    assert exc == {(1.6, 4)}, "1.6x/4deg2 failed the W3b gate at 1.60 sigma"
    assert not (lic & exc)


def test_a_cell_that_is_neither_licensed_nor_excluded_is_rejected(tmp_path):
    raw = _w4_raw()
    raw["preregistered"]["detection"]["excluded_cells"] = []
    with pytest.raises(ValueError, match="EXACTLY the ladder"):
        load_config(_w4_write(tmp_path, raw, "gap.yaml"), reload=True)


def test_the_primary_cell_must_be_a_licensed_one(tmp_path):
    """W5 tracks the primary; it may not sit on a cell that failed the gate."""
    raw = _w4_raw()
    raw["preregistered"]["detection"]["primary"]["rung"] = 1.6
    raw["preregistered"]["detection"]["primary"]["min_area_deg2"] = 4
    with pytest.raises(ValueError, match="not a LICENSED cell"):
        load_config(_w4_write(tmp_path, raw, "unlicensed.yaml"), reload=True)


def test_kmas_may_never_select(tmp_path):
    """PI decision D4, enforced in config rather than promised in prose."""
    raw = _w4_raw()
    raw["preregistered"]["detection"]["kmas"]["may_select"] = True
    with pytest.raises(ValueError, match="may_select must be false"):
        load_config(_w4_write(tmp_path, raw, "kmas_selects.yaml"), reload=True)


def test_kmas_recall_is_conditioned_on_emission_angle_not_sub_earth(tmp_path):
    """OUTLINE section 6's named failure mode, made unreachable."""
    raw = _w4_raw()
    raw["preregistered"]["detection"]["kmas"]["condition_on"] = "sub_earth_distance"
    with pytest.raises(ValueError, match="mu_to_winner"):
        load_config(_w4_write(tmp_path, raw, "subearth.yaml"), reload=True)


def test_the_gate_threshold_is_not_relaxed_for_the_upgrade():
    """gate_max_sigma stays 1.0, exactly as W3 first committed it."""
    from stereo_butterflai.config import load_config
    assert load_config().preregistered.gate_max_sigma == 1.0


def test_detect_sections_name_leaves_and_restamp_nothing():
    """Adding a whole pre-registered block must not stale W1/W2/W3/W3b."""
    from stereo_butterflai.config import (DETECT_SECTIONS, INGEST_SECTIONS,
                                          GEOMETRY_SECTIONS,
                                          PHOTOMETRY_SECTIONS,
                                          PHOTOMETRY_Q_SECTIONS, section_hash)
    assert "preregistered" not in DETECT_SECTIONS
    assert "preregistered.detection" in DETECT_SECTIONS
    # photometry is absent on purpose: a re-fit of epsilon must not restamp a
    # catalogue.  Which epsilon was used is an input sha256 in the manifest.
    assert "photometry" not in DETECT_SECTIONS

    # Both directions: a W4 edit must move the detect hash and move nothing
    # else.  (A config with no `detect` at all cannot be hashed for
    # DETECT_SECTIONS -- section_hash refuses a missing section, correctly --
    # so the test edits the block rather than removing it.)
    before = _w4_raw()
    after = _w4_raw()
    after["detect"]["qc"]["max_objects_per_frame"] = 999
    after["preregistered"]["detection"]["upgrade"]["k_ladder"] = [2.0, 3.0]

    assert section_hash(before, DETECT_SECTIONS) != section_hash(
        after, DETECT_SECTIONS), "a W4 edit must stale W4's own products"
    for name, sections in (("ingest", INGEST_SECTIONS),
                           ("geometry", GEOMETRY_SECTIONS),
                           ("photometry", PHOTOMETRY_SECTIONS),
                           ("photometry_q", PHOTOMETRY_Q_SECTIONS)):
        assert section_hash(before, sections) == section_hash(after, sections), (
            f"a W4 edit restamped the {name} products")


# ------------------------------------------------- the splitting rule (W6c)
def _rejects(tmp_path, key, value, match):
    """Flip one registered constant and show load_config refuses the file."""
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    raw["preregistered"]["splitting"][key] = value
    p = tmp_path / f"bad_{key}.yaml"
    p.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match=match):
        load_config(p, reload=True)
    load_config(reload=True)          # restore the real config for later tests


def test_the_splitting_rule_may_not_be_calibrated_on_the_sunspot_record(tmp_path):
    """The one thing this pre-registration exists to prevent.

    KMAS is near-side only and the near side rotates at hazard H1's period,
    so a threshold tuned to minimise blending would write an m = 3 term into
    the object definition Headline B exists to measure (hard rule 8, D4).
    """
    sp = load_config().preregistered.splitting
    assert sp is not None, "preregistered.splitting is missing"
    assert sp["may_use_kmas"] is False
    assert sp["agreement_is_outcome"] is True
    _rejects(tmp_path, "may_use_kmas", True, "may_use_kmas")


def test_only_the_rank_form_of_the_saddle_depth_is_licensed(tmp_path):
    """AUC 0.9835 in percentile points, 0.5824 in quiet-Sun units.

    The field-unit form is the number a reader computes first and the one
    that does not separate, so the config refuses to license it.
    """
    sp = load_config().preregistered.splitting
    # The NAME may change under re-registration (it did, 2026-12-16:
    # depth_aperture_pct -> depth_maxima_pct).  What may not change is that
    # the registered statistic is a WITHIN-FRAME PERCENTILE, and that the
    # field-unit form stays unlicensed.
    assert sp["statistic"].endswith("_pct"), \
        f"{sp['statistic']} is not a rank statistic"
    assert sp["field_unit_form_licensed"] is False
    _rejects(tmp_path, "field_unit_form_licensed", True,
             "field_unit_form_licensed")


def test_a_splitting_rule_forces_the_gate_and_the_recall_to_be_remeasured(tmp_path):
    """Both measurements belong to a DETECTOR, not to the data.

    Changing what an object is invalidates the W3b gate verdict and the KMAS
    recall curve alike; neither may be declared to transfer.
    """
    sp = load_config().preregistered.splitting
    for k in ("requires_gate_rerun", "requires_recall_rerun"):
        assert sp[k] is True, k
        _rejects(tmp_path, k, False, k)


def test_the_threshold_is_derived_and_never_set_by_hand(tmp_path):
    """Every quantity that determines theta is registered beside it.

    A hand-set threshold is a number with no procedure behind it, which is
    the opposite of a pre-registration.  The config accepts null (not yet
    calibrated) or a number; anything else is refused.
    """
    sp = load_config().preregistered.splitting
    for k in ("control", "control_verdict_source", "match_sep_deg",
              "match_mu", "matching", "track_set", "n_resample", "seed",
              "target_false_merge_rate"):
        assert k in sp, f"{k} determines theta and must be registered"
    assert sp["control_verdict_source"] == "euv_connectivity"
    assert 0.0 < sp["target_false_merge_rate"] < 0.5

    _rejects(tmp_path, "threshold_pct", "eleven", "threshold_pct")


def test_adding_the_splitting_block_staled_no_earlier_workstream():
    """Hard rule 12, demonstrated rather than promised.

    `preregistered:` is registered as DOTTED LEAVES, so a later workstream
    adding its own constants must not restamp an earlier stage's products.
    These are the published hashes of W3, W3b, W4, W5 and W6.
    """
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "pipelines"))
    import _w3_common, _w4_common, _w6_common

    assert _w3_common.work_hash().startswith("ec88fabc")
    assert _w3_common.work_hash_q().startswith("20df7e1e")
    assert _w4_common.work_hash_w4().startswith("edf5874a")
    assert _w4_common.work_hash_upgrade().startswith("f277d62c")
    assert _w4_common.work_hash_promoted().startswith("e83b7071")
    assert _w4_common.work_hash_track().startswith("e406c120")
    assert _w6_common.work_hash_crosslink().startswith("29a7a838")


# --------------------------------------------------------------- W10 / W10
# Headline A's pre-registration.  Same shape as the splitting block's tests
# above: every way the registration could be quietly weakened is refused by
# `load_config`, so weakening it is a visible edit to a tested rule and not
# an afternoon's convenience.

def _rejects_sv(tmp_path, path, value, match):
    """Flip one registered survival constant; show load_config refuses it.

    ``path`` is a dotted path inside ``preregistered.survival``.
    """
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    node = raw["preregistered"]["survival"]
    *parents, leaf = path.split(".")
    for k in parents:
        node = node[k]
    node[leaf] = value
    p = tmp_path / f"bad_sv_{path.replace('.', '_')}.yaml"
    p.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match=match):
        load_config(p, reload=True)
    load_config(reload=True)          # restore the real config for later tests


def test_headline_a_may_not_read_the_sunspot_record(tmp_path):
    """The far side is where Headline A lives and KMAS cannot reach it.

    Letting a near-side statistic in would put something rotating at exactly
    the Carrington rate -- hazard H1's period -- underneath the headline.
    """
    assert load_config().preregistered.survival["may_use_kmas"] is False
    _rejects_sv(tmp_path, "may_use_kmas", True, "may_use_kmas must be false")


def test_the_survival_denominator_may_not_see_past_the_crossing(tmp_path):
    """The one rule W10 must not break.

    A denominator selected on what happens AFTER the crossing contains only
    the passages identity already survived -- defect D26 rebuilt in a new
    shape, which is the whole reason this block exists.
    """
    q = load_config().preregistered.survival["qualifier"]
    assert q["may_use_post_crossing_information"] is False
    _rejects_sv(tmp_path, "qualifier.may_use_post_crossing_information",
                True, "D26 rebuilt in a new shape")


def test_the_terminator_gate_cannot_be_made_advisory(tmp_path):
    """It can halt W10, and an edit may not turn that off."""
    g = load_config().preregistered.survival["terminator_gate"]
    assert g["enforced"] is True and g["halts_w10"] is True
    _rejects_sv(tmp_path, "terminator_gate.enforced", False, "must be")
    _rejects_sv(tmp_path, "terminator_gate.halts_w10", False, "must be")
    # D30: a Poisson floor is the sd of a COUNT.
    _rejects_sv(tmp_path, "terminator_gate.significance_from", "poisson",
                "D30")


def test_all_three_survival_rungs_are_registered_and_s2_is_primary(tmp_path):
    """A bound that is dropped is a bound that cannot be quoted."""
    sv = load_config().preregistered.survival
    assert set(sv["definitions"]) == {"s1_track_identity",
                                      "s2_lineage_connectivity",
                                      "s3_spatial_recurrence"}
    assert sv["primary_definition"] == "s2_lineage_connectivity"
    _rejects_sv(tmp_path, "definitions",
                ["s1_track_identity", "s2_lineage_connectivity"],
                "must contain all of")


def test_the_s3_tolerance_is_derived_and_never_set_by_hand(tmp_path):
    """The splitting rule's `threshold_pct` pattern, one workstream later.

    Null until the place-matched null gives it.  A hand-set value is a
    number with no procedure behind it.
    """
    s3 = load_config().preregistered.survival["s3"]
    assert s3["tolerance_lat_deg"] is None
    assert s3["tolerance_lon_deg"] is None
    _rejects_sv(tmp_path, "s3.tolerance_lat_deg", "wide", "never set by hand")


def test_survival_purity_is_a_column_and_never_a_cut(tmp_path):
    """W6's answer to W6's problem, carried forward with W6's rule."""
    sv = load_config().preregistered.survival
    assert sv["purity_is_a_cut"] is False
    assert sv["published_subset"] == "clean"
    _rejects_sv(tmp_path, "purity_is_a_cut", True, "purity_is_a_cut")


def test_the_survival_nulls_keep_their_autocorrelation(tmp_path):
    """Defect D33, registered where W10 can reach it."""
    nl = load_config().preregistered.survival["nulls"]
    assert "epoch_shuffle" not in nl["surrogates"]
    assert nl["p_is_empirical"] is True and nl["validate_on_h0"] is True
    _rejects_sv(tmp_path, "nulls.surrogates",
                ["epoch_shuffle", "ft_surrogate"], "D33")
    _rejects_sv(tmp_path, "nulls.p_is_empirical", False, "D33")
    _rejects_sv(tmp_path, "nulls.validate_on_h0", False,
                "not checked is an assumption")


def test_the_earth_equivalent_arm_reports_both_denominators(tmp_path):
    """Neither may be quoted alone -- W5's own caution, registered."""
    ee = load_config().preregistered.survival["earth_equivalent"]
    assert ee["report_both_denominators"] is True
    _rejects_sv(tmp_path, "earth_equivalent.report_both_denominators",
                False, "neither may be quoted alone")


def test_no_measured_rate_may_be_registered(tmp_path):
    """Constants are registered; results are published in the report."""
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    raw["preregistered"]["survival"]["survival_rate"] = 0.42
    p = tmp_path / "bad_sv_rate.yaml"
    p.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match="no measured rate"):
        load_config(p, reload=True)
    load_config(reload=True)


def test_the_vacuous_statistic_is_superseded_in_place_not_edited():
    """A pre-registration that quietly loses the statistic it failed is not
    one.  `superseded_transfer_check` is the precedent, one block earlier.
    """
    pre = load_config().preregistered
    # The OLD constant is untouched and still says what it always said.
    assert (pre.tracker["survival_definition"]
            == "same_track_id_before_and_after_a_far_side_transit")
    # And the new block names it as superseded, with the reason.
    sv = pre.survival
    assert sv["supersedes"] == "tracker.survival_definition"
    assert sv["superseded_reason"] == "vacuous_by_construction_D26"
    assert sv["is_vacuous_check"] is True


def test_adding_the_survival_block_staled_no_earlier_workstream():
    """Hard rule 12 again, for the seventh key.

    Registering Headline A must not restamp W3's epsilon, W4's 2446
    detection shards, W5's 18 track sets or W6's cross-link.  These are the
    published hashes; if this test fails, the registration moved a product.
    """
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "pipelines"))
    import _w3_common, _w4_common, _w6_common

    assert _w3_common.work_hash().startswith("ec88fabc")
    assert _w3_common.work_hash_q().startswith("20df7e1e")
    assert _w4_common.work_hash_w4().startswith("edf5874a")
    assert _w4_common.work_hash_upgrade().startswith("f277d62c")
    assert _w4_common.work_hash_promoted().startswith("e83b7071")
    assert _w4_common.work_hash_track().startswith("e406c120")
    assert _w6_common.work_hash_crosslink().startswith("29a7a838")


def test_survival_sections_key_on_the_tracks_not_the_crosslink():
    """W10 reads NO KMAS quantity, so keying it on the cross-link would
    assert a dependency that does not exist -- defect D23's converse.
    """
    from stereo_butterflai.config import (SURVIVAL_SECTIONS, TRACK_SECTIONS,
                                          CROSSLINK_SECTIONS)
    assert SURVIVAL_SECTIONS == TRACK_SECTIONS + ("preregistered.survival",)
    assert "preregistered.crosslink" not in SURVIVAL_SECTIONS
    # And it is a DOTTED LEAF, not the whole `preregistered:` block (hard
    # rule 12): naming the block would go stale every time a LATER
    # workstream adds a constant.
    assert "preregistered" not in SURVIVAL_SECTIONS
