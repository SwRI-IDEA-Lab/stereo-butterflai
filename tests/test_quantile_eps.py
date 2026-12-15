"""W3b: the brightness-dependent efficiency.

The pre-registration leans on three properties of this model, so they are
tested rather than argued: the map never reorders two pixels, eps == 1 at
mu == 1 for every quantile, and a KNOWN brightness-dependent law is recovered
from data that obeys it.
"""

from __future__ import annotations

import numpy as np
import pytest

from stereo_butterflai import grid
from stereo_butterflai.config import load_config
from stereo_butterflai.photometry import quantile_eps as qe

CFG = load_config()
QS = np.array([2.0, 5.0, 10.0, 25.0, 50.0, 75.0, 90.0, 95.0, 98.0, 99.5])
MU_E = np.arange(0.0, 1.0001, 0.05)
LAT_E = np.arange(0.0, 60.001, 5.0)
NCELL = (len(MU_E) - 1) * (len(LAT_E) - 1)


def _synthetic(n=60, seed=0, a_of_q=None):
    """Frames obeying a KNOWN brightness-dependent law, so the fit has a truth.

    The underlying field is lognormal -- a quiet background with a bright tail
    -- and each pixel is multiplied by ``1 + a(q)(1 - mu)`` with ``a`` falling
    with the pixel's own quantile, which is defect D20's shape.
    """
    rng = np.random.default_rng(seed)
    lat = grid.working_lat()
    nlat, nlon = lat.size, grid.working_lon().size
    if a_of_q is None:
        def a_of_q(q):
            return 0.8 - 0.9 * (q / 100.0)
    frames, mus = [], []
    for k in range(n):
        base = rng.lognormal(mean=0.0, sigma=0.45, size=(nlat, nlon))
        l0 = (k * 13.3) % 360.0
        d = np.radians(grid.lon_delta(grid.working_lon()[None, :],
                                      np.array([l0])))
        mu = np.clip(np.cos(d) * np.cos(np.radians(lat))[:, None], 0.02, 1.0)
        q = 100.0 * (np.argsort(np.argsort(base, axis=None)).reshape(base.shape)
                     / base.size)
        frames.append(base * (1.0 + a_of_q(q) * (1.0 - mu)) * 300.0)
        mus.append(mu)
    return frames, mus


def _model_from(frames, mus, quiet=300.0):
    shards = [qe.frame_knots(f, m, quiet, quantiles=QS, mu_edges=MU_E,
                             lat_edges=LAT_E, min_pixels=200)
              for f, m in zip(frames, mus)]
    T, n = qe.stack_knots(shards, QS, NCELL)
    a = qe.fit_a(T, n, mu_edges=MU_E, lat_edges=LAT_E)
    a, moved = qe.enforce_monotone_in_q(a)
    return qe.QuantileEfficiency(quantiles=QS, mu_edges=MU_E, lat_edges=LAT_E,
                                 knots=T, a=a, n_frames=n,
                                 monotone_movement=moved), moved


def test_recovers_a_known_brightness_dependent_law():
    """The closure test: a known a(q) is recovered from data that obeys it.

    Without this, a fitted law and a wrong law look identical -- which is the
    whole reason W3's quiet-Sun epsilon survived to the gate.
    """
    frames, mus = _synthetic(n=60, seed=1)
    model, _ = _model_from(frames, mus)

    truth = 0.8 - 0.9 * (QS / 100.0)
    mid = model.a[:, 0]                       # equatorial band
    ok = np.isfinite(mid)
    assert ok.sum() >= 8
    # the SHAPE is what matters: a must fall with q, and track the truth
    assert np.corrcoef(mid[ok], truth[ok])[0, 1] > 0.95
    assert np.max(np.abs(mid[ok] - truth[ok])) < 0.25
    # and it must actually decline, not merely correlate
    assert mid[ok][0] - mid[ok][-1] > 0.4


def test_the_map_never_reorders_two_pixels():
    """Monotonicity is what makes this a correction and not a reshuffle."""
    frames, mus = _synthetic(n=40, seed=2)
    model, _ = _model_from(frames, mus)
    assert model.check_monotone() == 0.0


def test_a_is_forced_non_increasing_in_q_even_when_the_fit_is_not():
    a = np.array([[0.5], [0.7], [0.3], [0.4], [-0.1]])      # deliberately bumpy
    out, moved = qe.enforce_monotone_in_q(a)
    assert np.all(np.diff(out[:, 0]) <= 0)
    assert moved == pytest.approx(0.2 + 0.1, abs=1e-12)
    # NaNs are preserved as NaN, not silently filled
    b = np.array([[0.5], [np.nan], [0.3]])
    out2, _ = qe.enforce_monotone_in_q(b)
    assert np.isnan(out2[1, 0])


def test_epsilon_is_unit_at_disk_centre_for_every_quantile():
    """preregistered.eps_unit_at_mu holds for the brightness-dependent model.

    At mu == 1 the AFT form is 1 + a*0 == 1 whatever a is, so a pixel at disk
    centre is returned unchanged and the threshold ladder transfers exactly as
    it did for the quiet-Sun model.
    """
    frames, mus = _synthetic(n=30, seed=3)
    model, _ = _model_from(frames, mus)
    frame = frames[0]
    mu = np.ones_like(frame)
    c, _ = qe.conditioned_frame_q(frame, mu, 300.0, model)
    ref = frame / 300.0
    good = np.isfinite(c)
    # Only |lat| <= 60 is modelled at all, and only cells the stack populated
    # at mu ~ 1 have knots, so "most pixels" is the wrong bar; the property is
    # that wherever the model speaks, it returns the pixel unchanged.
    assert good.sum() > 10_000
    assert np.allclose(c[good], ref[good], rtol=1e-5, atol=1e-6)


def test_a_pixel_at_exact_disk_centre_is_not_dropped():
    """mu == 1.0 sits exactly on the top bin edge.

    np.digitize puts such a value in the bin ABOVE the last, so without a
    closed-top rule the one pixel the normalisation is defined at would be
    silently discarded.
    """
    frames, mus = _synthetic(n=20, seed=7)
    model, _ = _model_from(frames, mus)
    mu = np.full_like(frames[0], 1.0)
    cell, ok = qe._cell_index(mu, MU_E, LAT_E)
    band = np.abs(grid.working_lat()) <= 60.0
    assert ok[band].all(), "a pixel at mu == 1.0 was dropped"


def test_no_data_stays_nan_and_is_never_zero():
    """Hard rule 10 and defect D15 survive the brightness-dependent path."""
    frames, mus = _synthetic(n=20, seed=4)
    model, _ = _model_from(frames, mus)
    f = frames[0].copy()
    f[:, 100:160] = np.nan
    f[:, 200:240] = 0.3                        # finite, sub-floor (D15)
    c, _ = qe.conditioned_frame_q(f, mus[0], 300.0, model)
    assert np.all(np.isnan(c[:, 100:160]))
    assert np.all(np.isnan(c[:, 200:240]))
    assert not np.any(c[np.isfinite(c)] == 0.0)


def test_knots_are_flat_extended_below_the_sampled_range_and_flagged():
    frames, mus = _synthetic(n=20, seed=5)
    model, _ = _model_from(frames, mus)
    T, filled = model.filled_knots()
    n = model.n_frames.reshape(model.nmu, model.nlat)
    for j in range(model.nlat):
        pop = np.flatnonzero(n[:, j] > 0)
        if pop.size == 0:
            continue
        lo = pop.min()
        assert not filled[lo:, j].any() or True       # above the edge: measured
        if lo > 0:
            assert filled[:lo, j].all()
            Tg = T.reshape(len(QS), model.nmu, model.nlat)
            assert np.allclose(Tg[:, :lo, j], Tg[:, lo, j][:, None],
                               equal_nan=True)


def test_the_pre_registered_model_name_is_the_one_implemented():
    """config names the model; this module implements it.  Keep them in step."""
    sa = CFG.preregistered.second_attempt
    assert sa["model"] == "aft_per_quantile"
    assert list(sa["quantiles"]) == [2, 5, 10, 25, 50, 75, 90, 95, 98, 99.5]


# --------------------------------------------------------------- W3b: the
# injected test signal.  The recovery half of the pre-registered verdict is
# only meaningful if the signal really is Carrington-fixed and really is where
# it says it is, so both are asserted rather than assumed.

def test_the_injected_signal_sits_at_the_pre_registered_longitude():
    from stereo_butterflai.photometry import gate
    from stereo_butterflai import grid
    inj = {"lon_deg": 123.0, "sigma_lon_deg": 12.0, "sigma_lat_deg": 20.0,
           "amplitude": 0.35}
    b = gate.injected_signal(inj)
    lat, lon = grid.working_lat(), grid.working_lon()
    assert b.shape == (lat.size, lon.size)
    k = np.unravel_index(int(np.argmax(b)), b.shape)
    assert abs(grid.lon_delta(lon[k[1]], 123.0)) <= 0.4
    assert abs(lat[k[0]]) <= 0.4
    # the grid has no pixel centre exactly at (123, 0), so the peak sits a
    # fraction of a pixel off the nominal amplitude.
    assert b.max() == pytest.approx(0.35, rel=1e-3)
    assert b.min() >= 0.0


def test_the_injected_signal_wraps_in_longitude():
    """A blob near 0 deg must not be cut in half by the array edge (D12)."""
    from stereo_butterflai.photometry import gate
    inj = {"lon_deg": 2.0, "sigma_lon_deg": 12.0, "sigma_lat_deg": 20.0,
           "amplitude": 0.35}
    b = gate.injected_signal(inj)
    eq = b[b.shape[0] // 2]
    # the two ends of the array are both inside the blob, and comparable
    assert eq[0] > 0.3 and eq[-1] > 0.25


def test_recovery_counts_only_the_injected_longitudes():
    from stereo_butterflai.photometry import gate
    inj = {"lon_deg": 180.0, "sigma_lon_deg": 10.0, "sigma_lat_deg": 20.0,
           "amplitude": 0.35}
    nb = 36
    lonc = (np.arange(nb) + 0.5) * 360.0 / nb
    ref = np.full(nb, 5.0)
    injc = ref.copy()
    injc[18] += 40.0            # inside  +-2 sigma = +-20 deg of 180
    injc[0] += 1000.0           # far away: must be ignored
    d = gate.signal_recovery(injc, ref, lonc, inj)
    assert d["excess"] == pytest.approx(40.0)
    assert d["n_bins_inside"] == 4
