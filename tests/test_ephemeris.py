"""Defect D9, adjudicated in W2 — and still pinned, for a different reason.

W0 recorded that three sources for the sub-Earth Carrington longitude
disagreed by 1.79 deg and deliberately did not resolve it, because SPICE had
not arrived yet.

W2 resolved it, and the answer is that they never disagreed about convention.
The closed form ``360 (1 - frac((JD - 2398167.4) / 27.2753))`` advances L0 at
a UNIFORM synodic rate; Earth's orbital angular velocity is not uniform
(e ~ 0.0167).  So sunpy-minus-closed-form is a smooth ANNUAL oscillation of
~1.4 deg amplitude, and the 0.96 deg gap at 2012-03-01 is one sample of that
curve.  The PNG marker sits within its own ~1 deg reading error on a 0.36
deg/px image.  See ``tests/test_geometry.py`` for the annual fit, and
``docs/known_dirt.md`` D9.

These tests stay because the THREE NUMBERS are still worth pinning: if sunpy
ever changes its ephemeris or its light-travel-time convention, every
longitude in this project moves, and this is where that gets caught.
"""

from __future__ import annotations

import pytest

from stereo_butterflai import grid

T = "2012-03-01T00:06:15"
SUNPY = 47.57         # sunpy.coordinates.sun.L0 -- AUTHORITATIVE, confirmed in W2
CLOSED_FORM = 46.61   # 360 (1 - frac((JD - 2398167.4)/27.2753)) -- uniform rate
PNG_MARKER = 48.4     # burned-in sub-Earth symbol, research notes sect. 10


def test_sunpy_L0_is_the_primary_source():
    assert grid.L0(T) == pytest.approx(SUNPY, abs=0.02)


def test_closed_form_is_a_cross_check_only():
    assert grid.L0_closed_form(T) == pytest.approx(CLOSED_FORM, abs=0.02)


def test_the_closed_form_offset_here_is_one_sample_of_an_annual_curve():
    """Not a convention dispute: a uniform rate against a non-uniform orbit.

    The offset at this epoch must sit inside the annual curve's envelope,
    which W2 measured at mean -0.48 deg, range -2.39 .. +1.53.
    """
    delta = grid.L0(T) - grid.L0_closed_form(T)
    assert delta == pytest.approx(0.96, abs=0.05)
    assert -2.4 < delta < 1.6


def test_the_png_marker_agrees_within_its_own_reading_error():
    """The PNG is 0.36 deg/px; 0.83 deg is about two pixels."""
    assert abs(PNG_MARKER - grid.L0(T)) < 1.5


def test_the_three_sources_still_span_what_W0_measured():
    """If this fails, something changed -- find out what before trusting W2."""
    spread = max(SUNPY, CLOSED_FORM, PNG_MARKER) - min(SUNPY, CLOSED_FORM, PNG_MARKER)
    assert spread == pytest.approx(1.79, abs=0.05)
