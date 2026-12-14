"""The two measured hazards, as known-answer regression tests.

H1 (the m=3 observer-locked systematic) is the project's KILL CRITERION: if it
cannot be separated from real structure at the amplitude that matters, Headline
B is dead and the project is re-scoped to Headline A alone.  W3 is the gate.
These tests give W3 a calibrated instrument before it meets real data.

H2 (threshold non-stationarity) decides the detection policy in W4.
"""

from __future__ import annotations

import numpy as np
import pytest

from stereo_butterflai import grid

BAND = np.abs(grid.working_lat()) <= 60.0
CLEAN = [0, 1, 2, 5, 6, 7]     # frames 3 and 4 carry the no-coverage wedge


def _area(mask: np.ndarray) -> float:
    w = grid.cell_area_deg2(grid.working_lat())[:, None]
    return float(np.nansum(np.where(mask, w, 0.0)))


# ----------------------------------------------------------------- H1

def test_m3_field_amplitude_is_the_injected_six_percent(synthetic_manifest):
    from make_fixtures import m3_field
    f = m3_field(0)[0]
    amp = (f.max() - f.min()) / 2.0
    assert amp == pytest.approx(synthetic_manifest["m3_amplitude"], abs=1e-6)


def test_m3_dominates_the_observer_locked_term():
    """|FFT| must peak at m=3, as measured on the real data (4.4, 9.1, 24.4...)."""
    from make_fixtures import m3_field
    f = m3_field(0)[0]
    power = np.abs(np.fft.rfft(f - f.mean()))
    assert np.argmax(power[1:7]) + 1 == 3
    assert power[3] > 5.0 * max(power[1], power[2], power[4], power[5], power[6])


def test_m3_minima_sit_on_the_sub_observer_longitudes():
    """Minima under an observer, maxima on the seams -- EUV limb brightening."""
    from make_fixtures import m3_field, sub_observer_lons, M3_AMPLITUDE
    f = m3_field(0)[0]
    at_subs = np.interp(sub_observer_lons(0), grid.working_lon(), f)
    assert np.allclose(at_subs, 1.0 - M3_AMPLITUDE, atol=2e-3)


def test_m3_pattern_rotates_at_the_carrington_rate():
    """This is WHY H1 is dangerous: it rotates at the period Headline B targets."""
    from make_fixtures import sub_observer_lons, CARRINGTON_PERIOD_D, CADENCE_H
    d = grid.lon_delta(sub_observer_lons(1), sub_observer_lons(0))
    expected = -360.0 * (CADENCE_H / 24.0) / CARRINGTON_PERIOD_D
    assert np.allclose(d, expected, atol=1e-6)


def test_m3_amplitude_is_recoverable_from_the_cube(synthetic):
    """W3's job in miniature: recover the injected modulation from the frames."""
    frames, _, _ = synthetic
    f = frames[0]
    prof = np.nanmedian(f[BAND], axis=0)
    prof = prof / np.nanmedian(prof)
    power = np.abs(np.fft.rfft(prof - prof.mean()))
    # m=3 must be the strongest observer-locked mode present in the raw profile.
    assert np.argmax(power[1:9]) + 1 == 3


# ----------------------------------------------------------------- H2

def test_quiet_sun_falls_by_the_injected_amount(synthetic, synthetic_manifest):
    frames, _, _ = synthetic
    q = np.array([np.nanmedian(f[BAND]) for f in frames])
    fall = 1.0 - q[-1] / q[0]
    assert fall == pytest.approx(synthetic_manifest["quiet_sun_decay"], abs=0.02)
    # And it lands on the measured real-series endpoints, 373 -> 215 DN/s.
    assert 360.0 < q[0] < 395.0
    assert 205.0 < q[-1] < 230.0


def test_fixed_threshold_fails_and_relative_threshold_holds(synthetic):
    """THE detection-policy test.

    A fixed absolute threshold is not usable across the series; all thresholds
    must be relative to a per-frame quiet-Sun statistic.
    """
    frames, _, _ = synthetic
    fixed = np.array([_area(frames[i] > 1.9 * 373.0) for i in CLEAN])
    rel = np.array([_area(frames[i] > 1.9 * np.nanmedian(frames[i][BAND]))
                    for i in CLEAN])

    cv_fixed = fixed.std() / fixed.mean()
    cv_rel = rel.std() / rel.mean()

    assert cv_fixed > 0.30, "fixed threshold must visibly drift"
    assert cv_rel < 0.20, "relative threshold must be far steadier"
    assert cv_rel < cv_fixed / 2.0
    # The fixed threshold loses most of the catalogue by the end of the series.
    assert fixed[-1] < 0.5 * fixed[0]
    # The relative one does not.
    assert 0.8 < rel[-1] / rel[0] < 1.25
