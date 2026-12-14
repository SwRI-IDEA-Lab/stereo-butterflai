"""Defect D9: the three sub-Earth longitude sources disagree by ~1.8 deg.

This test does not adjudicate -- resolving the discrepancy is W2's job.  It
PINS the three values so that W2 starts from a measured fact, and so that a
silent change in sunpy's ephemeris is caught.
"""

from __future__ import annotations

import pytest

from stereo_butterflai import grid

T = "2012-03-01T00:06:15"
SUNPY = 47.57         # sunpy.coordinates.sun.L0 -- AUTHORITATIVE
CLOSED_FORM = 46.61   # 360 (1 - frac((JD - 2398167.4)/27.2753))
PNG_MARKER = 48.4     # read from the burned-in sub-Earth symbol, notes sect. 10


def test_sunpy_L0_is_the_primary_source():
    assert grid.L0(T) == pytest.approx(SUNPY, abs=0.02)


def test_closed_form_is_a_cross_check_only():
    assert grid.L0_closed_form(T) == pytest.approx(CLOSED_FORM, abs=0.02)


def test_the_three_sources_disagree_and_we_know_by_how_much():
    """If this fails, something changed -- find out what before trusting W2."""
    spread = max(SUNPY, CLOSED_FORM, PNG_MARKER) - min(SUNPY, CLOSED_FORM, PNG_MARKER)
    assert spread == pytest.approx(1.79, abs=0.05)
    assert abs(grid.L0(T) - grid.L0_closed_form(T)) < 1.5
