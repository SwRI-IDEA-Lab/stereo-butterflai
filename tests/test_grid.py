"""The coordinate conventions.  If these fail, everything downstream is wrong."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import ndimage

from stereo_butterflai import grid


def test_native_axes_are_hardcoded_not_from_wcs():
    lat, lon = grid.native_lat(), grid.native_lon()
    assert lat.shape == (1801,) and lon.shape == (3601,)
    # lat = (row - 900) * 0.1  -- linear latitude, NOT the sin-latitude the
    # header's CEA projection claims (correlation 0.843 vs 0.12).
    assert lat[0] == pytest.approx(-90.0) and lat[-1] == pytest.approx(90.0)
    assert lat[900] == pytest.approx(0.0)
    # lon = col * 0.1, origin at col 0 -- 180 deg from what CRPIX1=1801 implies.
    assert lon[0] == pytest.approx(0.0) and lon[-1] == pytest.approx(360.0)


def test_working_axes_and_the_edge_rule():
    lat, lon = grid.working_lat(), grid.working_lon()
    assert lat.shape == (450,) and lon.shape == (900,)
    assert lat[0] == pytest.approx(-89.85) and lat[-1] == pytest.approx(89.75)
    assert lon[0] == pytest.approx(0.15) and lon[-1] == pytest.approx(359.75)
    # Uniform 0.4 deg spacing.
    assert np.allclose(np.diff(lat), 0.4) and np.allclose(np.diff(lon), 0.4)
    # The documented polar asymmetry: 0.1 deg, and only at the top.
    assert (90.0 - lat[-1]) - (lat[0] + 90.0) == pytest.approx(0.1)


def test_wrap_and_signed_delta():
    assert grid.wrap_lon(-5.0) == pytest.approx(355.0)
    assert grid.wrap_lon(365.0) == pytest.approx(5.0)
    # The seam: 1 deg and 359 deg are 2 deg apart, not 358.
    assert grid.lon_delta(1.0, 359.0) == pytest.approx(2.0)
    assert grid.lon_delta(359.0, 1.0) == pytest.approx(-2.0)
    assert grid.lon_delta(180.0, 0.0) == pytest.approx(180.0)


def test_seam_straddling_object_is_one_object_not_two():
    """The wrap-around guard.

    Plain connected components split a region straddling lon 0/360 in two.
    Longitudinal doubling plus undouble_labels must recover it as one.
    """
    img = np.zeros((450, 900), dtype=bool)
    lon = grid.working_lon()
    img[200:240, (grid.lon_delta(lon, 2.0) > -10) & (grid.lon_delta(lon, 2.0) < 10)] = True

    naive, n_naive = ndimage.label(img)
    assert n_naive == 2, "fixture must actually straddle the seam"

    doubled, _ = ndimage.label(grid.double_longitude(img))
    folded = grid.undouble_labels(doubled, nlon=900)
    assert folded.max() == 1, "wrap-aware labelling must give exactly one object"
    assert (folded > 0).sum() == img.sum()


def test_undouble_preserves_separate_objects():
    img = np.zeros((450, 900), dtype=bool)
    img[100:120, 100:140] = True
    img[300:320, 500:560] = True
    doubled, _ = ndimage.label(grid.double_longitude(img))
    folded = grid.undouble_labels(doubled, nlon=900)
    assert folded.max() == 2


def test_area_closes_on_the_sphere():
    lat2d = np.repeat(grid.working_lat()[:, None], 900, axis=1)
    total = grid.cell_area_deg2(lat2d).sum()
    # cos-at-cell-centre quadrature; the 1.6e-6 residual is expected and
    # documented in grid.cell_area_deg2.  Do not "fix" it.
    assert total == pytest.approx(grid.SPHERE_DEG2, rel=1e-5)
    exact = grid.cell_area_deg2_exact(lat2d).sum()
    assert exact == pytest.approx(grid.SPHERE_DEG2, rel=1e-6)


def test_uhem_conversion_matches_the_sunspot_catalogues():
    # One full hemisphere is 1e6 uHem, by definition.
    assert grid.deg2_to_uhem(grid.SPHERE_DEG2 / 2) == pytest.approx(1e6)


def test_stereo_a_sign_convention():
    """A leads Earth, so sub-A sits at HIGHER Carrington longitude than L0."""
    assert grid.SUB_SPACECRAFT_SIGN["STEREO-A"] == +1
    assert grid.SUB_SPACECRAFT_SIGN["STEREO-B"] == -1
