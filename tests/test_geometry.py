"""W2 geometry: the emission-angle maps, the winner map, and the ephemeris.

NO NETWORK ANYWHERE.  The SPICE path needs mirrored kernels, so the tests that
would use it are skipped when the mirror is absent; everything that can be
checked from closed-form geometry and from sunpy's own ephemeris is checked
unconditionally.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from stereo_butterflai import grid
from stereo_butterflai.config import (GEOMETRY_SECTIONS, INGEST_SECTIONS,
                                      config_hash, load_config, section_hash)
from stereo_butterflai.geometry import emission, ephemeris, kernels, seams

# A plausible three-observer configuration: Earth, and A and B about 120 deg
# either side.  Distances are the real ones -- A inside 1 AU, B outside.
STATES = {
    "Earth": (131.6656, -7.2229, 0.9909),
    "STEREO-A": (263.001, 5.401, 0.9563),
    "STEREO-B": (351.527, 5.378, 1.0432),
}


# ------------------------------------------------------------ the formula

def test_mu_is_one_under_the_sub_observer_point():
    mu = emission.mu_map(100.0, 0.0, 1.0)
    i = int(np.argmin(np.abs(grid.working_lat() - 0.0)))
    j = int(np.argmin(np.abs(grid.lon_delta(grid.working_lon(), 100.0))))
    assert mu[i, j] == pytest.approx(1.0, abs=2e-4)


def test_the_limb_sits_inside_90_degrees_at_finite_distance():
    """mu = rho is the infinite-distance limit and puts the limb in the wrong place.

    At 1 AU the horizon is at 89.73 deg, not 90.  It matters because A and B
    are at DIFFERENT distances, so the error differs between observers -- at
    the seams, which is exactly where the winner is decided.
    """
    for r_au, want in ((1.0, 89.733), (0.9563, 89.721), (1.0432, 89.744)):
        rho = np.cos(np.radians(np.linspace(89.0, 90.0, 2001)))
        mu = emission.mu_from_rho(rho, r_au)
        horizon = np.degrees(np.arccos(rho[int(np.argmin(np.abs(mu)))]))
        assert horizon == pytest.approx(want, abs=0.01)
        assert horizon < 90.0


def test_mu_never_exceeds_one_and_is_negative_behind_the_limb():
    mu = emission.mu_map(0.0, 0.0, 1.0)
    assert np.nanmax(mu) <= 1.0 + 1e-6
    j = int(np.argmin(np.abs(grid.lon_delta(grid.working_lon(), 180.0))))
    assert mu[225, j] < 0


def test_a_missing_observer_propagates_as_nan_not_as_longitude_zero():
    """NaN in, NaN out.  STEREO-B after 2014-10-01 has no position at all."""
    mu = emission.mu_map(np.nan, np.nan, np.nan)
    assert mu.shape == (grid.WORKING_NLAT, grid.WORKING_NLON)
    assert np.isnan(mu).all()


# -------------------------------------------------------- the winner map

def test_winner_is_the_nearest_observer_at_its_own_sub_point():
    w = emission.winner_map(STATES)
    for name, (lon, lat, _r) in STATES.items():
        i = int(np.argmin(np.abs(grid.working_lat() - lat)))
        j = int(np.argmin(np.abs(grid.lon_delta(grid.working_lon(), lon))))
        assert w[i, j] == emission.OBSERVER_CODE[name]


def test_three_observers_leave_almost_nothing_unseen():
    w = emission.winner_map(STATES)
    assert (w == emission.NOBODY).mean() < 0.01


def test_one_observer_leaves_a_hemisphere_unseen():
    w = emission.winner_map({"Earth": STATES["Earth"]})
    frac = (w == emission.NOBODY).mean()
    assert 0.45 < frac < 0.55


def test_nobody_is_exactly_where_nearest_mu_is_nan():
    """Unobserved and seen-edge-on are different statements.

    Conflating them is defect D15 in miniature: an unobserved wedge that
    reports as ordinary data.
    """
    w = emission.winner_map(STATES)
    mu = emission.nearest_mu(STATES)
    assert np.array_equal(w == emission.NOBODY, ~np.isfinite(mu))


def test_the_two_winner_rules_agree_except_near_the_seams():
    a = emission.winner_map(STATES, rule="mu")
    b = emission.winner_map(STATES, rule="rho")
    differ = (a != b)
    # They can differ only in a narrow band; if they differed widely the two
    # candidate readings of the compositor's rule would not be testable.
    assert differ.mean() < 0.02


def test_winner_map_wraps_at_the_longitude_seam():
    """An observer sitting on lon 0 must own columns at BOTH ends (defect D12)."""
    w = emission.winner_map({"Earth": (0.0, 0.0, 1.0),
                             "STEREO-A": (120.0, 0.0, 1.0),
                             "STEREO-B": (240.0, 0.0, 1.0)})
    eq = w[int(grid.WORKING_NLAT // 2)]
    assert eq[0] == emission.OBSERVER_CODE["Earth"]
    assert eq[-1] == emission.OBSERVER_CODE["Earth"]


# -------------------------------------------------------------- the seams

def test_seams_fall_between_the_sub_observer_points():
    lons = seams.seam_longitudes(STATES)
    assert len(lons) == 3
    subs = sorted(v[0] for v in STATES.values())
    for L in lons:
        assert min(abs(grid.lon_delta(L, s)) for s in subs) > 30.0


def test_longest_run_wraps():
    m = np.array([1, 1, 0, 0, 0, 1, 1, 1], dtype=bool)
    start, length = seams.longest_run(m)
    assert (start, length) == (5, 5)


def test_longest_run_handles_all_and_none():
    assert seams.longest_run(np.zeros(10, dtype=bool)) == (-1, 0)
    assert seams.longest_run(np.ones(10, dtype=bool)) == (0, 10)


def test_a_synthetic_missing_observer_is_recovered_with_the_right_cutoff():
    """Build the hole geometry predicts, then ask the fitter to find it back."""
    cut = 70.0
    dead = seams.predicted_unobserved(STATES, missing="Earth", cutoff_deg=cut)
    frame = np.full((grid.WORKING_NLAT, grid.WORKING_NLON), 400.0, dtype="float32")
    frame[:, dead] = np.nan
    best = seams.fit_limb_cutoff(frame, STATES)[0]
    assert best["missing"] == "Earth"
    assert best["jaccard"] > 0.95
    assert abs(best["cutoff_deg"] - cut) < 3.0


def test_the_wedge_measurement_sees_sub_floor_noise_as_no_data():
    """D15: a missing observer written as near-zero noise, not NaN.

    The wedge measurement must read both encodings identically, or the D14
    frame and the two D15 frames are not comparable measurements.
    """
    cfg = load_config()
    floor = cfg.preregistered.low_signal_floor
    dead = seams.predicted_unobserved(STATES, missing="Earth", cutoff_deg=70.0)
    as_nan = np.full((grid.WORKING_NLAT, grid.WORKING_NLON), 400.0, dtype="float32")
    as_nan[:, dead] = np.nan
    as_noise = np.full_like(as_nan, 400.0)
    as_noise[:, dead] = floor / 20.0          # finite, sub-floor: the D15 shape
    assert np.array_equal(seams.no_data_columns(as_nan),
                          seams.no_data_columns(as_noise))


def test_seam_profile_is_relative_not_absolute():
    """Hard rule 2: never an absolute DN/s level (defect D4 / hazard H2).

    The same frame scaled by any factor must give the same profile, because
    the quiet Sun falls 401 -> 346 DN/s across the science window.
    """
    rng = np.random.default_rng(0)
    frame = (400.0 + 50 * rng.standard_normal(
        (grid.WORKING_NLAT, grid.WORKING_NLON))).astype("float32")
    a = seams.seam_profile(frame)
    b = seams.seam_profile(frame * 2.0)
    assert np.allclose(a, b, rtol=1e-4, equal_nan=True)


def test_seam_profile_wraps():
    """A discontinuity at longitude 0 must show up, not fall off an edge."""
    frame = np.full((grid.WORKING_NLAT, grid.WORKING_NLON), 400.0, dtype="float32")
    frame[:, :grid.WORKING_NLON // 2] = 600.0
    prof = seams.seam_profile(frame)
    assert prof[0] > 10 * np.median(prof)


# ---------------------------------------------------------- the ephemeris

def test_the_carrington_chain_reproduces_sunpys_own_L0_and_B0():
    """The ONE Carrington definition.

    SPICE supplies a position; this chain turns it into Carrington.  Feeding
    Earth's barycentric position through it must return exactly what
    ``grid.L0`` returns, or the ephemeris and the rest of the project are
    using two different conventions.
    """
    from astropy.coordinates import get_body_barycentric
    from astropy.time import Time
    from sunpy.coordinates.sun import B0

    ts = pd.to_datetime(["2012-03-01T00:06:15", "2013-03-11T12:06:15"], utc=True)
    at = Time(ts.tz_localize(None).to_pydatetime())
    b = get_body_barycentric("earth", at)
    lon, lat, r = ephemeris.to_carrington(b.x.to_value("km"), b.y.to_value("km"),
                                          b.z.to_value("km"), ts)
    for k, t in enumerate(ts):
        assert lon[k] == pytest.approx(grid.L0(t), abs=1e-4)
        assert lat[k] == pytest.approx(B0(at[k]).to_value("deg"), abs=1e-4)
        assert r[k] == pytest.approx(1.0, abs=0.02)


def test_d9_is_an_annual_curve_not_scatter():
    """Defect D9, adjudicated.

    The closed form advances the sub-Earth longitude at a UNIFORM synodic
    rate; Earth's orbital angular velocity is not uniform.  The difference is
    therefore a smooth annual oscillation of ~1.4 deg amplitude, not a
    disagreement about convention.
    """
    ts = pd.date_range("2011-02-01", "2014-08-18", freq="5D", tz="UTC")
    err = ephemeris.l0_closed_form_error(ts)
    d = err.delta_deg.values
    assert 1.0 < d.std() < 2.0
    assert -1.0 < d.mean() < 0.5
    t_years = (ts - ts[0]).total_seconds().values / (365.25 * 86400)
    A = np.column_stack([np.ones_like(t_years), np.cos(2 * np.pi * t_years),
                         np.sin(2 * np.pi * t_years)])
    coef, *_ = np.linalg.lstsq(A, d, rcond=None)
    amp = float(np.hypot(coef[1], coef[2]))
    resid = float(np.std(d - A @ coef))
    assert 1.0 < amp < 2.0
    assert resid < 0.5 * amp          # structure, not noise


def test_the_w0_pinned_d9_values_are_reproduced():
    err = ephemeris.l0_closed_form_error(
        pd.to_datetime(["2012-03-01T00:06:15"], utc=True))
    assert float(err.l0_sunpy.iloc[0]) == pytest.approx(47.57, abs=0.02)
    assert float(err.l0_closed_form.iloc[0]) == pytest.approx(46.61, abs=0.02)


def test_sign_convention_helper_flags_a_swapped_pair():
    """STEREO-A leads, B trails.  The notes record getting this backwards."""
    good = pd.DataFrame({"t_obs": [pd.Timestamp("2012-03-01", tz="UTC")],
                         "carr_lon_earth": [100.0],
                         "carr_lon_stereoa": [210.0],
                         "carr_lon_stereob": [0.0]})
    out = ephemeris.check_sign_convention(good)
    assert bool(out.sign_ok_stereoa.iloc[0]) and bool(out.sign_ok_stereob.iloc[0])
    swapped = good.rename(columns={"carr_lon_stereoa": "carr_lon_stereob",
                                   "carr_lon_stereob": "carr_lon_stereoa"})
    bad = ephemeris.check_sign_convention(swapped)
    assert not bool(bad.sign_ok_stereoa.iloc[0])


# ------------------------------------------------------------ the config

def test_geometry_kernels_are_pinned_with_exact_sizes():
    rows = kernels.kernel_rows()
    assert len(rows) >= 8
    assert all(r["bytes"] > 0 for r in rows)
    assert any(r["name"].endswith(".tls") for r in rows)       # leapseconds
    assert any("ahead" in r["name"] for r in rows)
    assert any("behind" in r["name"] for r in rows)


def test_kernel_dir_is_not_under_home():
    """Defect D10: /home has under 10 GB free."""
    assert "/home/" not in str(kernels.kernel_dir())


@pytest.mark.skipif(kernels.missing(), reason="SPICE kernels not mirrored")
def test_spice_and_the_closed_form_agree_on_earth():
    ts = pd.to_datetime(["2012-03-01T00:06:15"], utc=True)
    st = ephemeris.spice_states(ts, observers=["Earth"])
    assert float(st.carr_lon.iloc[0]) == pytest.approx(grid.L0(ts[0]), abs=1e-4)


@pytest.mark.skipif(kernels.missing(), reason="SPICE kernels not mirrored")
def test_spice_puts_a_ahead_and_b_behind():
    ts = pd.to_datetime(["2012-03-01T00:06:15"], utc=True)
    st = ephemeris.spice_states(ts).set_index("observer")
    a = grid.lon_delta(st.loc["STEREO-A", "carr_lon"], st.loc["Earth", "carr_lon"])
    b = grid.lon_delta(st.loc["STEREO-B", "carr_lon"], st.loc["Earth", "carr_lon"])
    assert a > 0 and b < 0
    assert abs(a - 110.0) < 5.0 and abs(b + 117.0) < 5.0


# ------------------------------------------------- the seam is a tilted curve

def test_the_seam_is_a_curve_and_the_tilt_is_bigger_than_the_search_window():
    """Measured, and the reason the stacked method exists.

    The boundary between two observers is where their claims are equal; with
    different sub-observer latitudes that is a tilted curve, not a meridian.
    On a realistic configuration it sweeps 13-14 deg across |lat| <= 45 --
    WIDER than the +/-12 deg window a seam is searched for in.  A median taken
    down each column would therefore smear the seam across the whole window
    and measure noise.
    """
    cur = seams.seam_curve(STATES)
    assert cur.shape[1] == 3
    tilts = [np.nanmax(cur[:, j]) - np.nanmin(cur[:, j]) for j in range(3)]
    assert max(tilts) > 12.0


def test_the_stacked_profile_recovers_a_planted_offset():
    """Plant a step at a known offset from the prediction; read it back."""
    offset = 2.0
    cur = seams.seam_curve(STATES)
    lon = grid.working_lon()
    # A little noise, because a noiseless frame has an exactly zero baseline
    # gradient and "contrast against zero" is not a number.  Real frames
    # always have a background.
    rng = np.random.default_rng(5)
    frame = (400.0 + 4 * rng.standard_normal(
        (grid.WORKING_NLAT, grid.WORKING_NLON))).astype("float32")
    band = np.flatnonzero(np.abs(grid.working_lat()) <= 45.0)
    for r, row in enumerate(band):
        if not np.isfinite(cur[r, 0]):
            continue
        j = int(np.argmin(np.abs(grid.lon_delta(lon, cur[r, 0] + offset))))
        frame[row, j:] += 200.0          # a step of known position
    prof = seams.stacked_seam_profile(frame, cur[:, 0], 12.0)
    got = seams.measure_seam_stacked(prof, 12.0)
    assert abs(got["residual_deg"] - offset) <= grid.WORKING_D
    assert got["contrast"] > 5.0


def test_the_stacked_profile_is_flat_when_there_is_no_seam():
    """The null: smooth data must not produce a peak worth believing."""
    rng = np.random.default_rng(3)
    frame = (400.0 + 5 * rng.standard_normal(
        (grid.WORKING_NLAT, grid.WORKING_NLON))).astype("float32")
    cur = seams.seam_curve(STATES)
    prof = seams.stacked_seam_profile(frame, cur[:, 0], 12.0)
    got = seams.measure_seam_stacked(prof, 12.0)
    assert got["contrast"] < 2.0


def test_mu_and_winner_is_bitwise_the_two_separate_functions():
    """The combined one-pass form exists only for speed; it must not differ."""
    mu, win = emission.mu_and_winner(STATES)
    assert np.array_equal(mu, emission.nearest_mu(STATES), equal_nan=True)
    assert np.array_equal(win, emission.winner_map(STATES))


def test_mu_and_winner_handles_a_two_observer_configuration():
    """STEREO-B after 2014-10-01: NaN position, not a fourth observer."""
    st = dict(STATES)
    st["STEREO-B"] = (np.nan, np.nan, np.nan)
    mu, win = emission.mu_and_winner(st)
    assert emission.OBSERVER_CODE["STEREO-B"] not in np.unique(win)
    assert (win == emission.NOBODY).mean() > 0.1      # a real gap appears
    assert np.array_equal(win == emission.NOBODY, ~np.isfinite(mu))
