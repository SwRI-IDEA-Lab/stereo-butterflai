"""The real frames and their known-bad headers (defects D1, D2, D3).

These tests assert the archive's defects are STILL PRESENT.  If the archive is
reprocessed with a correct WCS, these fail -- which is the point: we find out
through a failing test rather than through a silent 180 deg longitude shift in
every result.
"""

from __future__ import annotations

import numpy as np
import pytest

from stereo_butterflai.io import fits_map


def test_wcs_is_still_wrong_on_both_axes(real_headers):
    assert real_headers, "no real headers committed"
    for name, h in real_headers.items():
        assert fits_map.wcs_is_known_bad(dict(h)), name
        # CTYPE2='CRLT-CEA' with CDELT2=0.1 would span only +/-57.3 deg over
        # 1801 px, which is impossible for a 180-degree map.
        assert h["CTYPE2"].strip() == "CRLT-CEA"
        assert float(h["CDELT2"]) == 0.1
        assert int(h["NAXIS2"]) == 1801
        span = float(h["CDELT2"]) * int(h["NAXIS2"])
        assert span < 181.0, "a correct CEA header would not span < 181 deg here"
        # CRPIX1=1801 puts the longitude origin 180 deg from where it is.
        assert int(h["CRPIX1"]) == 1801


def test_no_date_obs_so_time_comes_only_from_the_filename(real_headers):
    """Defect D2.  Anything that loses the filename loses the observation time."""
    for name, h in real_headers.items():
        assert "DATE-OBS" not in h, name
        assert "BUNIT" not in h, name


def test_header_date_is_the_reprocessing_boundary(real_headers):
    """Defect D3: DATE is a bulk reprocessing date, not an observation time."""
    for name, h in real_headers.items():
        assert str(h["DATE"]).startswith("2016-01-26"), (name, h["DATE"])


def test_real_frames_sit_in_the_science_window(real_frames):
    """0.00% longitude gap is what defines the science window."""
    _, meta = real_frames
    for e in meta["frames"]:
        assert e["native_lon_gap_frac"] == pytest.approx(0.0, abs=1e-6)
        assert e["native_nan_frac"] < 0.001
        assert e["native_shape"] == [1801, 3601]


def test_quiet_sun_is_near_the_measured_2011_13_level(real_frames):
    _, meta = real_frames
    for e in meta["frames"]:
        # Notes record ~354-375 DN/s whole-map median for 2011-2014; measured
        # over |lat| < 60 it sits a little higher.
        assert 300.0 < e["native_quiet_sun"] < 450.0


def test_reduced_fixture_geometry(real_frames):
    z, meta = real_frames
    assert z["data"].shape == (3, 180, 360)
    assert z["lat"][0] == pytest.approx(-89.55) and z["lat"][-1] == pytest.approx(89.45)
    assert z["lon"][0] == pytest.approx(0.45) and z["lon"][-1] == pytest.approx(359.45)
    assert np.isfinite(z["data"]).mean() > 0.99
