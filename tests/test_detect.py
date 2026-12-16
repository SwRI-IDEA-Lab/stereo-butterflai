"""W4: the conditioned_q cubes, the detector, and the restricted ladder.

Synthetic throughout, by the same discipline as the rest of the suite: these
run with no built products.  The checks that need the real 2446-frame cubes --
bitwise cube-vs-function, agreement with W3b's object shards -- live in
``pipelines/verify_w4.py``, which is where this project puts measurements
against things it did not write.

THE TEST THAT MATTERS HERE is :func:`test_the_parity_rule_is_out_of_sample`.
W3b's gate verdict only licenses the field it scored, and that field is defined
by a one-line parity rule.  If W4's copy of that rule disagreed with W3b's by a
single rotation, half the frames would be conditioned by a model that saw them,
the out-of-sample guarantee would be void, and nothing would look wrong.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai import grid
from stereo_butterflai.config import (DETECT_SECTIONS, load_config,
                                      section_hash)
from stereo_butterflai.detect import baseline
from stereo_butterflai.photometry import quantile_eps as qe

CFG = load_config()


# --------------------------------------------------------- the parity rule

class _FakeModel:
    """Stands in for a fitted model: only ``split`` is read by the rule."""

    def __init__(self, split: str) -> None:
        self.split = split


def test_the_parity_rule_is_out_of_sample():
    """An even-rotation frame must be conditioned by the ODD-fit model.

    Named for the data the model SAW, so "even" is the model fitted on even
    rotations and must therefore never be applied to an even-rotation frame.
    """
    from condition_cube_q import model_for
    models = {"even": _FakeModel("even"), "odd": _FakeModel("odd")}
    for rot in range(2106, 2154):
        used = model_for(models, "parity", rot).split
        assert used != ("even" if rot % 2 == 0 else "odd"), (
            f"rotation {rot} was conditioned by the model that saw it")
        assert used == ("odd" if rot % 2 == 0 else "even")


def test_w4_and_w3b_apply_the_same_parity_rule():
    """The gate's rule and the cube's rule are the same rule.

    They are separate functions -- importing ``test_h1_q`` into the cube stage
    would pull in the whole gate -- so the agreement is asserted, not assumed.
    """
    from condition_cube_q import model_for as w4_model_for
    import test_h1_q as w3b
    models = {"even": _FakeModel("even"), "odd": _FakeModel("odd")}
    for rot in range(2100, 2160):
        assert (w4_model_for(models, "parity", rot).split
                == w3b.model_for(models, rot).split), f"rotation {rot}"


def test_the_all_split_ignores_the_rotation():
    """The robustness variant uses one model for every frame, by definition."""
    from condition_cube_q import model_for
    models = {"all": _FakeModel("all")}
    assert {model_for(models, "all", r).split for r in range(2106, 2154)} == {"all"}


def test_the_rotation_number_comes_from_the_one_carrington_definition():
    """Hard rule 11: never the closed form, and never a second copy of it."""
    import inspect

    import condition_cube_q
    src = inspect.getsource(condition_cube_q._rotation_of)
    assert "carrington_rotation" in src
    assert "L0_closed_form" not in src
    assert "27.2753" not in src, (
        "a transcribed rotation period is a second definition of Carrington")


# ------------------------------------------------- the pre-registered ladder

def test_the_primary_cell_is_licensed_and_unique():
    from _w4_common import all_cells, is_licensed, licensed_cells, primary_cell
    p = primary_cell()
    assert is_licensed(p["rung"], p["min_area_deg2"])
    assert (p["rung"], p["min_area_deg2"]) == (1.9, 15.0)
    assert p["detector"] == "baseline" and p["eps_split"] == "parity"
    assert len(licensed_cells()) == 5
    assert len(all_cells()) == 6, "every ladder x floor cell must be detected"
    assert len(set(all_cells())) == 6


def test_the_excluded_cell_is_detected_but_not_licensed():
    """1.6x / 4 deg2 failed the W3b gate at 1.60 sigma.

    It is kept so the restriction stays visible in the product and auditable
    in W8, and flagged so no statistic can default to it.
    """
    from _w4_common import all_cells, excluded_cells, is_licensed
    assert excluded_cells() == [(1.6, 4.0)]
    assert (1.6, 4.0) in all_cells()
    assert not is_licensed(1.6, 4.0)


def test_detect_sections_do_not_depend_on_the_epsilon_fit():
    """A re-fit of epsilon must not restamp a finished catalogue.

    Which epsilon was used is recorded as an input sha256 in the manifest,
    which is a stronger statement than a hash of the settings that made it.
    """
    assert "photometry" not in DETECT_SECTIONS
    assert "geometry" not in DETECT_SECTIONS
    assert "preregistered" not in DETECT_SECTIONS
    assert "preregistered.detection" in DETECT_SECTIONS


def test_w4_pipelines_do_not_choose_their_own_work_hash():
    """W2 section 8: writer and reader computed the hash separately and drifted.

    Each stage uses ONE shared, named hash function -- never ``section_hash``
    inline.  Which one it uses is a separate question, settled per stage by
    what that stage actually reads (hard rule 12) and pinned by
    ``test_the_cube_stage_keys_on_w3b_s_hash_not_w4_s``: the cube stage takes
    W3b's, detection takes W4's.  This guard is about the shape of the call,
    not about which hash, because over-specifying it here once forced the
    cube stage onto the wrong one.
    """
    for name in ("condition_cube_q.py", "detect_frames.py",
                 "build_catalogue.py", "benchmark_kmas.py"):
        path = ROOT / "pipelines" / name
        if not path.exists():
            continue
        src = path.read_text()
        # The allowed shapes are the four shared, named helpers in
        # _w4_common / _w3_common.  `work_hash_for` is the promotion's
        # addition: it maps a detector name onto one of the others, so the
        # stage still never picks a hash by hand -- it picks a DETECTOR, and
        # one place decides what that detector's key is.
        assert any(f"{fn}(" in src for fn in
                   ("work_hash_w4", "work_hash_q", "work_hash_for",
                    "work_hash_promoted")), name
        assert "section_hash(" not in src, (
            f"{name} computes its own section hash instead of calling a "
            "shared one")


# ------------------------------------------------------------- conditioning

def _synthetic_model() -> qe.QuantileEfficiency:
    """A small, deliberately sign-reversing a(lat, q), like the real one."""
    quantiles = np.array([10.0, 50.0, 90.0])
    mu_edges = np.array([0.0, 0.5, 1.0])
    lat_edges = np.array([0.0, 90.0])
    ncell = (len(mu_edges) - 1) * (len(lat_edges) - 1)
    knots = np.tile(np.array([0.5, 1.0, 2.0])[:, None], (1, ncell))
    a = np.array([[0.4], [0.1], [-0.2]])          # non-increasing in q
    return qe.QuantileEfficiency(
        quantiles=quantiles, mu_edges=mu_edges, lat_edges=lat_edges,
        knots=knots, a=a, n_frames=np.full(ncell, 10.0),
        monotone_movement=0.0, split="synthetic")


def test_epsilon_is_one_at_disk_centre_for_every_quantile():
    """The convention that lets the pre-registered ladder transfer verbatim.

    Checked through ``conditioned_frame_q``, the function of record, rather
    than against the coefficients: at mu == 1 the contrast must be exactly
    I / quiet_sun for EVERY brightness quantile, however steep a(lat, q) is.
    That is what makes the W0 ladder mean the same thing on this field.
    """
    m = _synthetic_model()
    nlat, nlon = grid.WORKING_NLAT, grid.WORKING_NLON
    qs = 300.0
    # A frame that spans the knot range, so pixels land in every quantile bin.
    rng = np.random.default_rng(0)
    frame = qs * rng.uniform(0.3, 2.5, size=(nlat, nlon))
    mu = np.ones((nlat, nlon))                 # every pixel at disk centre
    c, extrap = qe.conditioned_frame_q(frame, mu, qs, m)
    # Compared at the dtype the function produces.  The invariant is exact --
    # dividing by 1.0 changes nothing -- so the only admissible difference is
    # the float32 round of I / quiet_sun itself.
    expect = (frame / qs).astype(c.dtype)
    ok = np.isfinite(c)
    assert ok.any()
    assert np.array_equal(c[ok], expect[ok]), (
        f"eps != 1 at mu == 1; worst |diff| "
        f"{np.nanmax(np.abs(c[ok] - expect[ok])):.3e}")


def test_the_conditioning_map_never_reorders_two_pixels():
    """The isotonic constraint, which is what makes the correction safe.

    A non-monotone epsilon could map a dimmer pixel above a brighter one, and
    a detector run on the result would be measuring the correction.
    """
    m = _synthetic_model()
    assert m.check_monotone() <= 1e-9


def test_conditioning_carries_the_no_data_mask_rather_than_recomputing_it():
    """Defect D16 / hard rule 13: the DN/s floor never touches a contrast."""
    m = _synthetic_model()
    nlat, nlon = grid.WORKING_NLAT, grid.WORKING_NLON
    frame = np.full((nlat, nlon), 300.0)
    frame[0, :] = np.nan
    mu = np.full((nlat, nlon), 0.8)
    c, _ = qe.conditioned_frame_q(frame, mu, 300.0, m)
    assert np.all(np.isnan(c[0, :])), "NaN must propagate from the raw frame"
    assert np.isfinite(c[1:, :]).any()
    assert np.nanmedian(c) < 10.0, (
        "a contrast is of order 1; if the 10 DN/s floor were applied to it, "
        "~96% of the field would be deleted (D16)")


# ---------------------------------------------------------------- the detector

def test_a_seam_straddling_object_is_one_object_not_two():
    """Defect D12, at the level that matters.

    This is the test that fails if the longitude doubling is ever removed --
    which is the only reason the doubling is there.  OUTLINE section 4 notes
    that wrap-around is unaddressed across the entire literature, so the
    comparison against constant padding is also the contribution.
    """
    from scipy import ndimage

    nlat, nlon = grid.WORKING_NLAT, grid.WORKING_NLON
    field = np.ones((nlat, nlon))
    mid = nlat // 2
    field[mid - 5:mid + 5, -6:] = 5.0          # half the blob at lon ~ 359
    field[mid - 5:mid + 5, :6] = 5.0           # half at lon ~ 0

    labels, areas = baseline.detect(field, 2.0, 1.0)
    assert len(areas) == 1, f"wrap-safe detection found {len(areas)} objects"

    # The same blob, labelled WITHOUT doubling, is two -- so the guard can fail.
    naive = ndimage.label(field > 2.0)[0]
    assert naive.max() == 2, "the control must split it, or this proves nothing"


def test_the_threshold_is_a_multiple_of_the_fields_own_level():
    """Hard rule 2 and defect D17 together.

    The conditioned_q band median is NOT 1.0 -- epsilon is normalised at disk
    centre, not at the band median -- so a rung must be measured against the
    field, never against a hard-coded reference.
    """
    nlat, nlon = grid.WORKING_NLAT, grid.WORKING_NLON
    field = np.full((nlat, nlon), 0.78)        # a plausible conditioned level
    measured = baseline.threshold_level(field, 1.9, reference=None)
    assert measured == pytest.approx(1.9 * 0.78, rel=1e-9)
    assert measured != pytest.approx(1.9), (
        "a conditioned field whose median is 0.78 must not be thresholded as "
        "though its quiet Sun were 1.0 (D17)")


# ------------------------------------------------------- object attributes

def _blob(rows, cols, nlat=None, nlon=None, value=5.0):
    nlat = nlat or grid.WORKING_NLAT
    nlon = nlon or grid.WORKING_NLON
    f = np.ones((nlat, nlon))
    f[np.ix_(rows, cols)] = value
    return f


def test_a_seam_straddling_object_reports_a_circular_extent():
    """An object across 0/360 has no meaningful lon_min.

    The bounding box is reported as a start longitude plus an extent, read
    circularly, so it stays meaningful for the objects the whole wrap
    machinery exists to keep whole.
    """
    from stereo_butterflai.detect import attributes

    nlat, nlon = grid.WORKING_NLAT, grid.WORKING_NLON
    mid = nlat // 2
    rows = list(range(mid - 4, mid + 4))
    cols = list(range(nlon - 5, nlon)) + list(range(0, 5))
    field = _blob(rows, cols)

    labels, areas = baseline.detect(field, 2.0, 1.0)
    assert len(areas) == 1
    att = attributes.measure(labels, areas, contrast=field,
                             mu=np.full((nlat, nlon), 0.9),
                             winner=np.ones((nlat, nlon), dtype="uint8"))
    assert bool(att["straddles_seam"][0]) is True
    # 10 occupied columns at 0.4 deg/px
    assert att["lon_extent_deg"][0] == pytest.approx(10 * 360.0 / nlon, rel=1e-6)
    # it starts in the 350s, not at 0
    assert att["lon_start"][0] > 300.0


def test_an_ordinary_object_does_not_claim_to_straddle():
    from stereo_butterflai.detect import attributes

    nlat, nlon = grid.WORKING_NLAT, grid.WORKING_NLON
    mid = nlat // 2
    field = _blob(list(range(mid - 4, mid + 4)), list(range(400, 410)))
    labels, areas = baseline.detect(field, 2.0, 1.0)
    att = attributes.measure(labels, areas, contrast=field,
                             mu=np.full((nlat, nlon), 0.9),
                             winner=np.ones((nlat, nlon), dtype="uint8"))
    assert bool(att["straddles_seam"][0]) is False
    assert att["lon_extent_deg"][0] == pytest.approx(10 * 360.0 / nlon, rel=1e-6)


def test_attributes_carry_the_geometry_w6_and_w9_need():
    """mu and winner at the centroid, and the epsilon-extrapolated fraction.

    W6 mitigation 1: condition on emission angle to the WINNING observer, not
    on distance from the sub-Earth point.  That is carried per object so a
    later workstream cannot get it backwards from a centroid and a guess.
    """
    from stereo_butterflai.detect import attributes

    nlat, nlon = grid.WORKING_NLAT, grid.WORKING_NLON
    mid = nlat // 2
    field = _blob(list(range(mid - 4, mid + 4)), list(range(400, 410)))
    mu = np.full((nlat, nlon), np.nan)
    mu[:, 395:415] = 0.42
    winner = np.full((nlat, nlon), 2, dtype="uint8")
    extrap = np.zeros((nlat, nlon), dtype=bool)
    extrap[:, 400:405] = True

    labels, areas = baseline.detect(field, 2.0, 1.0)
    att = attributes.measure(labels, areas, contrast=field, mu=mu,
                             winner=winner, eps_extrapolated=extrap,
                             coverage=np.ones((nlat, nlon), dtype="uint8"))
    assert att["mu_centroid"][0] == pytest.approx(0.42)
    assert att["winner_centroid"][0] == 2
    assert att["eps_extrapolated_frac"][0] == pytest.approx(0.5)
    assert att["coverage_frac"][0] == pytest.approx(1.0)
    assert att["peak_contrast"][0] == pytest.approx(5.0)
    assert set(attributes.COLUMNS) <= set(att)


# --------------------------------------------------------------------- QC

def test_the_wedge_mask_removes_finite_pixels_and_says_how_many():
    """The count is the measurement that justifies the mask.

    Measured on the parity cube, 22.8% of the 2011-10-27 wedge was still
    FINITE after _mask_low -- pixels in a region no observer imaged, which a
    detector would otherwise happily find objects in.
    """
    from stereo_butterflai.detect import qc

    nlat, nlon = grid.WORKING_NLAT, grid.WORKING_NLON
    field = np.full((nlat, nlon), 1.0)
    field[:, :100] = np.nan                 # already no-data
    mask = np.zeros((nlat, nlon), dtype=bool)
    mask[:, :150] = True                    # the predicted-unobserved wedge
    out, killed = qc.apply_wedge(field, mask)
    assert killed == nlat * 50, "only the FINITE pixels count as removed"
    assert np.all(np.isnan(out[:, :150]))
    assert np.all(np.isfinite(out[:, 150:]))


def test_qc_flags_a_frame_and_never_drops_it():
    from stereo_butterflai.detect import qc

    limits = {"min_objects_per_frame": 1, "max_objects_per_frame": 300,
              "max_largest_object_fraction": 0.35}
    # four equal objects: the largest is 25% of the area, under the 0.35 limit
    assert qc.frame_qc([10.0, 10.0, 10.0, 10.0], limits) == []
    # three objects where one is 39% of the area IS flagged, correctly
    assert qc.frame_qc([10.0, 12.0, 9.0], limits) == ["one_object_dominates"]
    assert "too_few_objects" in qc.frame_qc([], limits)
    assert "too_many_objects" in qc.frame_qc([1.0] * 301, limits)
    assert "one_object_dominates" in qc.frame_qc([100.0, 1.0], limits)
    assert "wedge_masked" in qc.frame_qc([10.0], limits, wedge_masked=True)
    assert set(qc.frame_qc([100.0, 1.0], limits)) <= set(qc.QC_FLAGS)


def test_the_area_floor_is_applied_after_labelling():
    """Why W4's per-cell detection equals W3b's detect-then-filter.

    ``detect`` labels the thresholded field and only then drops objects below
    the floor, so the set of objects at floor 15 is exactly the objects at
    floor 4 with area >= 15.  That equivalence is what lets W4 reproduce
    W3b's counts, and therefore what lets the gate's verdict transfer.
    """
    nlat, nlon = grid.WORKING_NLAT, grid.WORKING_NLON
    mid = nlat // 2
    field = np.ones((nlat, nlon))
    field[mid - 10:mid + 10, 200:240] = 5.0        # big
    field[mid - 2:mid + 2, 500:504] = 5.0          # small

    _, big = baseline.detect(field, 2.0, 15.0)
    _, small = baseline.detect(field, 2.0, 1.0)
    assert sorted(big) == sorted(a for a in small if a >= 15.0)
    assert len(small) > len(big), "the control must find more, or this is vacuous"


def test_the_cube_stage_keys_on_w3b_s_hash_not_w4_s():
    """A stage's ledger keys on the sections THAT STAGE reads (hard rule 12).

    `condition_cube_q.py` materialises `conditioned_frame_q` and nothing
    else: it never reads the ladder, the area floors or the KMAS path.
    Keying it on DETECT_SECTIONS made every cube go stale the moment W4
    edited a block the stage does not look at -- the same fault the rule
    exists to prevent, one level further in.  Caught by verify_w4 check 4
    reporting "0 of 2446 conditioned"; pinned here so it cannot come back.
    """
    import ast
    import pathlib

    src = (pathlib.Path(__file__).resolve().parents[1]
           / "pipelines" / "condition_cube_q.py").read_text()
    tree = ast.parse(src)
    called = {n.func.id for n in ast.walk(tree)
              if isinstance(n, ast.Call) and isinstance(n.func, ast.Name)}
    assert "work_hash_q" in called, "the cube stage must key on W3b's hash"
    assert "work_hash_w4" not in called, (
        "the cube stage must not key on the detection hash")


def test_the_detection_stage_does_key_on_a_detection_hash():
    """The converse, so the first test cannot be satisfied by deleting both.

    Detection DOES read the ladder and the floors, so a ladder edit must make
    its shards stale -- and it must NEVER key on the cube's photometry hash,
    which would make a re-fit of epsilon restamp a catalogue.

    Since the promotion, the stage routes through ``work_hash_for(detector)``
    rather than naming one key, because there are now two detection products:
    the baseline's, on ``work_hash_w4``, and the promoted adaptive one, on
    ``work_hash_promoted``.  What must stay true is that whichever it picks is
    a DETECTION key, chosen in one shared place.
    """
    import ast
    import pathlib

    src = (pathlib.Path(__file__).resolve().parents[1]
           / "pipelines" / "detect_frames.py").read_text()
    called = {n.func.id for n in ast.walk(ast.parse(src))
              if isinstance(n, ast.Call) and isinstance(n.func, ast.Name)}
    assert called & {"work_hash_for", "work_hash_w4", "work_hash_promoted"}
    assert "work_hash_q" not in called, (
        "the detection stage must not key on the cube's photometry hash")


def test_work_hash_for_maps_each_detector_to_a_distinct_key():
    """The promotion's whole safety argument, in one assertion.

    Three detection products coexist: the baseline catalogue the W3b gate was
    measured on, stage 5's gate shards, and the promoted adaptive catalogue.
    If any two shared a key, promoting would silently stale or overwrite the
    evidence for the promotion itself.
    """
    import sys
    sys.path.insert(0, str(ROOT / "pipelines"))
    from _w4_common import (work_hash_for, work_hash_promoted,  # noqa: PLC0415
                            work_hash_upgrade, work_hash_w4)
    assert work_hash_for("baseline") == work_hash_w4()
    assert work_hash_for("adaptive") == work_hash_promoted()
    keys = {work_hash_w4(), work_hash_upgrade(), work_hash_promoted()}
    assert len(keys) == 3, "two detection products share a resume key"


def test_the_promotion_keeps_the_baseline_catalogue():
    """`keep_baseline_catalogue` is validated, not merely intended.

    The baseline catalogue is the evidence behind the gate transfer that
    licensed the promotion.  Overwriting it would make the promotion
    unauditable -- the same argument that keeps 1.6x/4 deg2 in the table with
    licensed = False.
    """
    import sys
    sys.path.insert(0, str(ROOT / "pipelines"))
    from build_catalogue import catalogue_path            # noqa: PLC0415
    assert catalogue_path("parity", "baseline") != catalogue_path("parity",
                                                                  "adaptive")
    promo = load_config().preregistered.promotion
    assert promo["keep_baseline_catalogue"] is True
    assert promo["primary"]["detector"] == "adaptive"
    # and the promoted primary k is ON the pre-registered ladder, so it is a
    # cell the gate actually scored rather than one invented afterwards
    ladder = [float(k) for k in
              load_config().preregistered.detection["upgrade"]["k_ladder"]]
    assert float(promo["primary"]["rung"]) in ladder


def test_the_catalogue_goes_where_the_config_says():
    """`paths.catalog` has named this directory since W0.  Hard-coding
    `data_root/catalog` put the headline deliverable somewhere the config
    did not point at -- two paths that can drift, which is the same fault
    `references.kmas_csv` exists to avoid."""
    import sys
    import pathlib
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]
                           / "pipelines"))
    import _w4_common as w4
    from stereo_butterflai.config import load_config
    assert w4.catalog_dir() == load_config().path("catalog")


# ================================================== W4 stage 5: the upgrade

def _adaptive_frame(seed: int = 7) -> np.ndarray:
    """A conditioned-like frame: background near 1 with a few bright blobs."""
    from stereo_butterflai import grid as g
    rng = np.random.default_rng(seed)
    f = 1.0 + 0.05 * rng.standard_normal((g.WORKING_NLAT, g.WORKING_NLON))
    lat = g.working_lat()[:, None]
    lon = g.working_lon()[None, :]
    for clon, clat in ((60.0, 10.0), (200.0, -20.0), (300.0, 5.0)):
        d2 = (g.lon_delta(lon, clon) ** 2 + (lat - clat) ** 2) / 8.0 ** 2
        f = f + 3.0 * np.exp(-0.5 * d2)
    return f


def test_the_adaptive_threshold_is_relative_not_absolute():
    """Hard rule 2, for the upgrade.

    ``mu + k*sigma`` is measured on THIS frame, so a frame rescaled by any
    positive constant -- which is what D4/H2 does to the quiet Sun across the
    series, 373 -> 215 DN/s -- must detect exactly the same objects.  An
    absolute threshold would not.
    """
    from stereo_butterflai.detect import adaptive
    f = _adaptive_frame()
    lab_a, area_a, lvl_a = adaptive.detect_adaptive(f, 3.0, 15.0)
    lab_b, area_b, lvl_b = adaptive.detect_adaptive(0.4 * f, 3.0, 15.0)
    assert len(area_a) > 0
    assert np.allclose(lvl_b, 0.4 * lvl_a, rtol=1e-12)
    assert np.array_equal(lab_a, lab_b)
    assert np.allclose(area_a, area_b)


def test_the_upgrade_reuses_the_baseline_morphology_exactly():
    """PI decision D1's claim, enforced: ONE detector, two threshold policies.

    If the upgrade grew its own morphology, a gate difference between the two
    detectors would no longer be attributable to the threshold alone -- and
    the comparison stage 5 exists to make would mean nothing.
    """
    from stereo_butterflai.detect import adaptive, baseline
    f = _adaptive_frame()
    lvl = adaptive.adaptive_level(f, 3.0)
    lab_u, area_u, lvl_u = adaptive.detect_adaptive(f, 3.0, 4.0)
    lab_b, area_b = baseline.detect(f, float("nan"), 4.0, absolute=lvl)
    assert lvl_u == lvl
    assert np.array_equal(lab_u, lab_b)
    assert area_u == area_b


def test_the_adaptive_detector_keeps_a_seam_object_whole():
    """Defect D12 again, because the upgrade is a NEW entry point.

    The doubling lives in ``baseline.detect``, so this passes by construction
    today.  It is here so that an upgrade which ever grows its own morphology
    fails instead of silently splitting every seam-straddling object in two.
    """
    from stereo_butterflai import grid as g
    from stereo_butterflai.detect import adaptive
    f = 1.0 + np.zeros((g.WORKING_NLAT, g.WORKING_NLON))
    lat = g.working_lat()[:, None]
    lon = g.working_lon()[None, :]
    d2 = (g.lon_delta(lon, 0.0) ** 2 + (lat - 0.0) ** 2) / 7.0 ** 2
    f = f + 4.0 * np.exp(-0.5 * d2)
    labels, areas, _ = adaptive.detect_adaptive(f, 3.0, 4.0)
    assert len(areas) == 1, "the seam object was split"
    cols = np.nonzero(labels == 1)[1]
    assert cols.min() == 0 and cols.max() == g.WORKING_NLON - 1


def test_no_dn_per_second_floor_touches_the_adaptive_statistic():
    """Defect D16 / hard rule 13, at the one new place a floor could creep in.

    The conditioned field is of order 1 and the floor is 10 DN/s.  Applying it
    here would delete essentially the whole band; the statistic must instead
    read the NaN that conditioning already carried (hard rule 10).
    """
    from stereo_butterflai.detect import adaptive
    from stereo_butterflai.io import fits_map
    f = _adaptive_frame()
    s = adaptive.field_stats(f)
    band = np.abs(grid.working_lat()) <= 60.0
    assert s["n"] == int(band.sum()) * grid.WORKING_NLON
    assert 0.5 < s["mu"] < 2.0
    # and the NaN upstream conditioning carries IS honoured
    g2 = f.copy()
    g2[:, :100] = np.nan
    assert adaptive.field_stats(g2)["n"] < s["n"]
    # the regression this test exists for: flooring a contrast is catastrophic
    floored = fits_map._mask_low(f)
    assert np.isnan(floored).mean() > 0.95, (
        "if this ever stops being true the D16 trap has changed shape")


def test_the_sigma_clip_is_a_diagnostic_and_narrows_sigma():
    """The published statistic, kept available and kept labelled.

    arXiv:2609.00225 IV.1 uses iterative sigma-clipping; the pre-registration
    names plain moments.  Both must exist, and they must differ -- if clipping
    changed nothing there would be no finding to report.
    """
    from stereo_butterflai.detect import adaptive
    f = _adaptive_frame()
    plain = adaptive.field_stats(f)
    clip = adaptive.field_stats(f, sigma_clip=3.0)
    assert clip["n_clipped"] > 0
    assert clip["sd"] < plain["sd"]
    assert adaptive.adaptive_level(f, 3.0, sigma_clip=3.0) < \
        adaptive.adaptive_level(f, 3.0)


def test_the_published_area_floor_is_below_both_preregistered_floors():
    """A number the report states, computed rather than typed.

    arXiv:2609.00225 IV.1 gives "approximately 120 MSH".  That is about
    2.5 deg^2, below both pre-registered floors -- so the floors are NOT
    inherited from that paper, and the report must not imply they are.
    """
    from stereo_butterflai.detect import adaptive
    deg2 = adaptive.msh_to_deg2(120.0)
    assert 2.0 < deg2 < 3.0
    assert deg2 < min(load_config().preregistered.min_area_deg2)


def test_upgrade_sections_name_leaves_and_restamp_nothing():
    """Hard rule 12 for stage 5, and the W3b precedent it copies.

    Registering the upgrade's own key must not declare stages 1-4 stale: 2446
    detection shards and the catalogue are on the other side of that hash.
    """
    from stereo_butterflai.config import (DETECT_SECTIONS, GEOMETRY_SECTIONS,
                                          INGEST_SECTIONS, PHOTOMETRY_SECTIONS,
                                          PHOTOMETRY_Q_SECTIONS,
                                          UPGRADE_SECTIONS, section_hash)
    assert "preregistered" not in UPGRADE_SECTIONS
    assert "preregistered.second_attempt" in UPGRADE_SECTIONS
    assert set(DETECT_SECTIONS) < set(UPGRADE_SECTIONS)
    raw = load_config().raw
    # the key is genuinely its own, not an alias of the detection key
    assert section_hash(raw, UPGRADE_SECTIONS) != section_hash(raw, DETECT_SECTIONS)
    # and the five earlier keys are what they were before stage 5 existed
    for sections, want in (
            (INGEST_SECTIONS, "20866adf"), (GEOMETRY_SECTIONS, "0a62e1f6"),
            (PHOTOMETRY_SECTIONS, "ec88fabc"), (PHOTOMETRY_Q_SECTIONS, "20df7e1e"),
            (DETECT_SECTIONS, "edf5874a")):
        assert section_hash(raw, sections).startswith(want)


def test_the_upgrade_stage_keys_on_its_own_named_hash():
    """W2 section 8's structural guard, extended to stage 5."""
    import ast
    src = (ROOT / "pipelines" / "test_h1_upgrade.py").read_text()
    called = {n.func.id for n in ast.walk(ast.parse(src))
              if isinstance(n, ast.Call) and isinstance(n.func, ast.Name)}
    assert "work_hash_upgrade" in called
    assert "section_hash" not in called
    assert "work_hash_w4" not in called, (
        "stage 5 reads preregistered.second_attempt, which the detection "
        "hash does not cover")


def test_the_promotion_rule_cannot_be_decided_on_the_clipped_diagnostic():
    """The one way stage 5 could become a second bite at a gate.

    The clipped moments are the published statistic and are reported; the
    pre-registration names the plain ones.  Promotion must read ``plain`` and
    nothing else, so this reads the source rather than trusting the prose.
    """
    src = (ROOT / "pipelines" / "test_h1_upgrade.py").read_text()
    i = src.index("PROMOTION IS DECIDED ON THE PRE-REGISTERED POLICY ALONE")
    block = src[i:i + 600]
    assert 'g_u = gdf[(gdf.variant == "conditioned_q") & (gdf.policy == "plain")]' in block
    assert 'r_u = rdf[(rdf.variant == "conditioned_q") & (rdf.policy == "plain")]' in block
    # the verdict is computed from g_u/r_u, never from the clipped frames
    v = src[src.index("promote = bool("):]
    assert v.startswith("promote = bool(n_pass >= 5 and rec_ok)")


# --------------------------------------------- what W5 tracks is a decision
def test_the_tracking_choice_cannot_revoke_the_promotion():
    """The PI chose the baseline for W5 AFTER a gate promoted the adaptive
    detector.  Both must hold at once.

    The failure this guards is subtle and would look like tidying up: someone
    notices that config says the adaptive detector is primary while W5 tracks
    the baseline, concludes one of them is stale, and "fixes" it.  That would
    delete a pre-registered gate verdict with a completeness measurement --
    decision D4 wearing a different hat.
    """
    cfg = load_config()
    trk = cfg.preregistered.tracking
    promo = cfg.preregistered.promotion
    assert trk["detector"] == "baseline"
    assert trk["revokes_promotion"] is False
    # and the promotion is untouched by it
    assert promo["promoted"] is True
    assert promo["primary"]["detector"] == "adaptive"


def _config_with_tracking(tmp_path, **overrides):
    """Load the real config with preregistered.tracking edited.

    Round-tripped through YAML and ``load_config`` rather than mutated in
    memory, so the test exercises the validator exactly as a config edit
    would reach it.
    """
    import yaml                                              # noqa: PLC0415
    from stereo_butterflai.config import CONFIG_PATH, load_config  # noqa: PLC0415, E501
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    raw["preregistered"]["tracking"].update(overrides)
    out = tmp_path / "project.yaml"
    out.write_text(yaml.safe_dump(raw))
    return load_config(out, reload=True)


def test_a_tracking_block_that_claims_to_revoke_is_rejected(tmp_path):
    """The validator refuses it, rather than the convention living in prose."""
    with pytest.raises(ValueError, match="revokes_promotion"):
        _config_with_tracking(tmp_path, revokes_promotion=True)


def test_tracking_may_only_name_a_licensed_cell(tmp_path):
    """1.6x / 4 deg2 is in the catalogue with licensed = False because W3b
    excluded it.  W5 must not be able to track it."""
    with pytest.raises(ValueError, match="licensed_cells"):
        _config_with_tracking(tmp_path, rung=1.6, min_area_deg2=4)


def test_the_tracking_key_stales_tracks_and_nothing_else():
    """A fifth resume key, for the same reason there were four.

    Re-deciding what W5 tracks must not restamp the promoted catalogue or the
    gate verdict: both were settled by their own pre-registered rules before
    this choice existed.
    """
    import sys
    sys.path.insert(0, str(ROOT / "pipelines"))
    from _w4_common import (work_hash_promoted, work_hash_track,  # noqa: PLC0415
                            work_hash_upgrade, work_hash_w4)
    keys = {work_hash_w4(), work_hash_upgrade(), work_hash_promoted(),
            work_hash_track()}
    assert len(keys) == 4


def test_tracking_names_a_catalogue_that_exists_or_says_so():
    """W5 imports one function and never guesses a filename."""
    import sys
    sys.path.insert(0, str(ROOT / "pipelines"))
    from _w4_common import tracking_catalogue, tracking_choice  # noqa: PLC0415
    t = tracking_choice()
    name = tracking_catalogue().name
    # the baseline's filename is the unprefixed one -- unchanged since W4
    # stage 3, which is what keeps it addressable
    assert name == "detections_w4_parity.parquet"
    assert t["detector"] == "baseline" and t["reason"] == "completeness"
