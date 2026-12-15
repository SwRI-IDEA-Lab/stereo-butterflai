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

    One function, in ``_w4_common``.  A call site that computes its own is the
    bug this guard exists for, so the guard reads the call sites.
    """
    for name in ("condition_cube_q.py",):
        src = (ROOT / "pipelines" / name).read_text()
        assert "work_hash_w4()" in src, name
        assert "section_hash(" not in src, (
            f"{name} computes its own section hash instead of using "
            "_w4_common.work_hash_w4()")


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
