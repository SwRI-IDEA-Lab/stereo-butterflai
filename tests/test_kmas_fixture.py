"""The KMAS near-side reference excerpt, and its known defect F2 (our D6).

W6 consumes KMAS to build the cross-link, the recurrence linkage table and the
sunspot-likelihood score.  F2 -- a group_id REUSED for physically distinct
groups -- corrupts exactly the field W6(b) depends on, and it corrupts
LIFETIMES specifically, which is this project's comparison axis.  These tests
pin the defect so the repair guard has a positive case.
"""

from __future__ import annotations

import numpy as np
import pytest


EXPECTED_COLUMNS = [
    "latitude", "longitude", "area_obs", "area_corr", "area_corr_unc",
    "area_umbra_obs", "area_umbra_corr", "group_id", "group_id_orig",
    "hemisphere", "dist_center", "cycle", "area_corr_dbcal",
]


def test_schema(kmas):
    for c in EXPECTED_COLUMNS:
        assert c in kmas.columns, c


def test_longitude_is_carrington_not_central_meridian_distance(kmas):
    """Verified in scoping: longitude joins directly onto the EUV maps.

    All rows satisfy |lon - L0| < 90 deg against the closed-form sub-Earth
    longitude, with a median offset near zero -- i.e. KMAS records every group
    present each day, roughly symmetric about central meridian, unlike the
    GPR/DPD composite where 83% of first observations are east of CM.
    """
    from stereo_butterflai import grid

    sub = kmas[(kmas.group_id.notna()) & (kmas.latitude != 0)].copy()
    assert len(sub) > 100
    t = (sub.year.astype(int).astype(str) + "-"
         + sub.month.astype(int).astype(str).str.zfill(2) + "-"
         + sub.day.astype(int).astype(str).str.zfill(2) + "T12:00:00")
    l0 = np.array([grid.L0_closed_form(x) for x in t])
    cmd = grid.lon_delta(sub.longitude.values, l0)

    assert np.abs(cmd).max() < 90.0
    assert abs(np.median(cmd)) < 20.0, "should be roughly symmetric about CM"


def test_dist_center_is_not_the_heliocentric_angle(kmas):
    """Scoping found median 98.2, p95 161.3, max 177.2 -- not an emission angle.

    Whatever its units, W2 must compute the emission angle itself from
    lat/lon, L0 and B0.  This test exists so nobody reaches for the column.
    """
    d = kmas["dist_center"].dropna()
    assert d.max() > 90.0, "a heliocentric angle could not exceed 90 deg"


def test_f2_defective_ids_are_present_for_the_repair_guard(kmas):
    """Defect D6/F2: a group_id reused for physically distinct groups."""
    sub = kmas[kmas.group_id.notna()]
    span = sub.groupby("group_id")["date_ord"].agg(lambda s: s.max() - s.min())
    bad = span[span > 35]
    assert len(bad) >= 5, "fixture must carry F2 cases"
    # No physical sunspot group lives this long; these are distinct groups.
    assert bad.max() > 300
    assert "KMAS_2012_354" in bad.index


def test_f2_inflates_lifetime_which_is_our_comparison_axis(kmas):
    sub = kmas[kmas.group_id.notna()]
    span = sub.groupby("group_id")["date_ord"].agg(lambda s: s.max() - s.min())
    clean, bad = span[span <= 35], span[span > 35]
    assert clean.median() < 15.0
    assert bad.median() > 100.0 * clean.median() / 10.0


def test_june_2012_window_matches_the_real_euv_fixture(kmas, real_frames):
    """The cross-link needs KMAS and EUV at matching epochs."""
    _, meta = real_frames
    euv_month = {e["t_obs"][:7] for e in meta["frames"]}
    assert euv_month == {"2012-06"}
    june = kmas[(kmas.year == 2012) & (kmas.month == 6)]
    assert len(june) > 100
    assert june.group_id.nunique() > 10
