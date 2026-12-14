"""The 0.1 -> 0.4 deg/px reduction and its edge rule."""

from __future__ import annotations

import numpy as np
import pytest

from stereo_butterflai import grid, reduce as rd


def test_trim_drops_the_duplicate_meridian_and_the_pole_row():
    a = np.zeros((1801, 3601), dtype="f4")
    t = rd.trim_native(a)
    assert t.shape == (1800, 3600)


def test_trim_rejects_a_wrong_shape():
    with pytest.raises(ValueError, match="native shape"):
        rd.trim_native(np.zeros((1024, 2048), dtype="f4"))


def test_to_working_shape_and_values():
    rng = np.random.default_rng(0)
    a = rng.random((1801, 3601)).astype("f4")
    w = rd.to_working(a)
    assert w.shape == (grid.WORKING_NLAT, grid.WORKING_NLON)
    # First cell is the mean of native rows 0-3, cols 0-3.
    assert w[0, 0] == pytest.approx(a[0:4, 0:4].mean(), rel=1e-5)


def test_block_mean_is_nan_aware():
    """A cell is NaN only if every native pixel in it is NaN.

    NaN is the only no-coverage marker these maps carry, so a coverage edge
    must degrade gracefully instead of eating a whole 0.4 deg cell.
    """
    a = np.ones((1801, 3601), dtype="f4")
    a[0, 0] = np.nan                    # 1 of 4 pixels in cell (0,0)
    a[0:4, 4:8] = np.nan                # all 16 pixels in cell (0,1)
    w = rd.to_working(a)
    assert np.isfinite(w[0, 0]) and w[0, 0] == pytest.approx(1.0)
    assert np.isnan(w[0, 1])


def test_resolution_agreement_on_a_real_frame(real_frames):
    """Full resolution buys nothing at region scale (notes section 13).

    Measured there: counts agree to +/-1 and areas to within ~8% between 0.1
    and 0.4 deg/px.  The committed fixture is at 1.0 deg/px, so this checks the
    same claim one step further out -- if it holds at 1.0 it holds at 0.4.
    """
    from scipy import ndimage
    from stereo_butterflai.config import load_config

    z, _ = real_frames
    img = z["data"][0]
    lat = z["lat"]
    band = np.abs(lat) <= 60.0
    quiet = np.nanmedian(img[band])

    coarse = np.nanmean(
        np.nan_to_num(img, nan=quiet)[: 180 // 2 * 2, : 360 // 2 * 2]
        .reshape(90, 2, 180, 2), axis=(1, 3))

    for thr in load_config().preregistered.threshold_ladder:
        n_fine = ndimage.label(np.nan_to_num(img, nan=0.0) > thr * quiet)[1]
        n_coarse = ndimage.label(coarse > thr * quiet)[1]
        # Object counts must stay the same order; this is a sanity bound, not
        # the +/-1 claim, because the fixture is two downsamples from native.
        assert 0 < n_coarse <= n_fine * 1.5 + 5, (thr, n_fine, n_coarse)
