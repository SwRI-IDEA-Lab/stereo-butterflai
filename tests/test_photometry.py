"""W3: the centre-to-limb stack, the efficiency field, conditioning, the gate.

THE TEST THAT MATTERS IS :func:`test_closure_recovers_injected_epsilon`.  W3 is
the project's gate, and a gate is only worth its verdict if the machinery
behind it can be shown to recover a KNOWN answer.  A fitted epsilon and a wrong
epsilon look identical on real data; on synthetic data with an epsilon put in
by hand they do not.
"""

from __future__ import annotations

import numpy as np
import pytest

from stereo_butterflai import grid
from stereo_butterflai.config import (PHOTOMETRY_SECTIONS, load_config,
                                      section_hash)
from stereo_butterflai.detect import baseline
from stereo_butterflai.geometry import emission
from stereo_butterflai.photometry import clv, condition, decompose, efficiency, gate
from stereo_butterflai.photometry.efficiency import EfficiencyModel

CFG = load_config()
LAT = grid.working_lat()
PCTS = [10, 25, 50]


def _states(day: float) -> dict[str, tuple[float, float, float]]:
    """Three observers ~120 deg apart, drifting, at realistic distances."""
    l0 = (100.0 - 13.2 * day) % 360.0
    return {
        "Earth": (l0, 3.0, 1.0),
        "STEREO-A": ((l0 + 110 + 0.06 * day) % 360.0, -2.0, 0.956),
        "STEREO-B": ((l0 - 110 - 0.06 * day) % 360.0, 1.0, 1.043),
    }


def _truth_model() -> EfficiencyModel:
    """A known epsilon: strong limb brightening at the equator, weaker poleward."""
    lat_c = clv.bin_centres(clv.bin_edges(CFG.photometry["lat_bins"]))
    a1 = 0.90 - 0.006 * lat_c          # falls with latitude, as measured
    return EfficiencyModel(
        model="aft", lat_centres=lat_c, coeffs=a1[:, None],
        mu_fit_lo=np.zeros_like(lat_c), scale=np.full_like(lat_c, 400.0),
        n_cells=np.zeros_like(lat_c, dtype=int), rms=np.zeros_like(lat_c))


def _synthetic_frames(n: int = 60, seed: int = 7):
    """Frames built as quiet_sun(t) * epsilon(mu, lat) * (1 + plage), plus noise.

    The plage sits at FIXED Carrington longitudes, so a method that cannot
    separate the geometry from the Sun will absorb it into epsilon and fail
    the closure.
    """
    rng = np.random.default_rng(seed)
    truth = _truth_model()
    lon = grid.working_lon()
    plage = np.zeros((grid.WORKING_NLAT, grid.WORKING_NLON))
    for lon0, lat0 in [(40.0, 12.0), (200.0, -15.0), (300.0, 8.0)]:
        d2 = (grid.lon_delta(lon[None, :], lon0) ** 2
              + (LAT[:, None] - lat0) ** 2)
        plage += 1.8 * np.exp(-d2 / (2 * 9.0 ** 2))

    frames, mus, winners, qs, times = [], [], [], [], []
    for i in range(n):
        day = i * 0.5
        st = _states(day)
        mu, win = emission.mu_and_winner(st)
        eps, _ = truth.evaluate(mu, LAT[:, None])
        level = 400.0 - 0.6 * day                 # hazard H2's secular decline
        f = level * eps * (1.0 + plage)
        f = f * (1.0 + 0.01 * rng.standard_normal(f.shape))
        f = np.where(np.isfinite(mu), f, np.nan)
        frames.append(f)
        mus.append(mu)
        winners.append(win)
        qs.append(float(np.nanmedian(f[np.abs(LAT) <= 60])))
        times.append(np.datetime64("2012-01-01") + np.timedelta64(12 * i, "h"))
    return truth, frames, mus, winners, qs, times


# ----------------------------------------------------------- the closure test

def test_closure_recovers_injected_epsilon():
    """Inject a KNOWN epsilon, run stack -> fit -> condition, recover it.

    This is the test the gate's credibility rests on.  Tolerances are loose
    enough for 60 frames of synthetic noise and tight enough that a sign
    error, a normalisation error or a latitude mix-up all fail it.
    """
    truth, frames, mus, winners, qs, times = _synthetic_frames()
    mu_e = clv.bin_edges(CFG.photometry["mu_bins"])
    lat_e = clv.bin_edges(CFG.photometry["lat_bins"])
    mu_c, lat_c = clv.bin_centres(mu_e), clv.bin_centres(lat_e)

    import pandas as pd
    shards = []
    for i, (f, mu, w, q) in enumerate(zip(frames, mus, winners, qs)):
        out = clv.frame_tracer(f, mu, w, q, mu_edges=mu_e, lat_edges=lat_e,
                               percentiles=PCTS, min_pixels=20)
        d = pd.DataFrame(out)
        d["frame_index"] = i
        d["rotation"] = 2100 + i // 54
        shards.append(d)
    stack = clv.stack_frames(shards, percentiles=PCTS, min_frames=10,
                             min_pixels=2000)
    stack["mu_centre"] = mu_c[stack["mu_bin"].to_numpy()]
    stack["lat_centre"] = lat_c[stack["lat_bin"].to_numpy()]

    fit = efficiency.fit_efficiency(stack, model="aft", tracer="p10",
                                    min_frames=10, min_pixels=2000)

    # The shape is what conditioning uses, so the shape is what is checked.
    probe_mu = np.array([0.35, 0.5, 0.7, 0.9])
    for lc in (7.5, 27.5, 47.5):
        want, _ = truth.evaluate(probe_mu, np.full_like(probe_mu, lc))
        got, _ = fit.evaluate(probe_mu, np.full_like(probe_mu, lc))
        assert np.allclose(got, want, rtol=0.06), (
            f"|lat|~{lc}: recovered epsilon {got} vs injected {want}")

    # And the conditioned frame must come back flat in mu.
    c, extrap = condition.conditioned_frame(frames[0], mus[0], qs[0], fit)
    band = np.abs(LAT) <= 45
    m, cc = mus[0][band], c[band]
    ok = np.isfinite(m) & np.isfinite(cc) & (m > 0.3)
    lo = np.median(cc[ok & (m < 0.5)])
    hi = np.median(cc[ok & (m > 0.8)])
    assert abs(lo / hi - 1.0) < 0.05, (
        f"conditioned contrast still varies with mu: {lo:.3f} vs {hi:.3f}")
    # Extrapolation must be exactly where mu fell below the fit edge, and
    # nowhere else -- the flag is W9's handle on those pixels, so it has to
    # mean precisely that.
    edge = np.interp(np.abs(LAT), fit.lat_centres, fit.mu_fit_lo)[:, None]
    assert np.array_equal(extrap, np.isfinite(mus[0]) & (mus[0] < edge))


# --------------------------------------------------------------- conventions

def test_epsilon_is_unit_at_disk_centre_and_ladder_transfers():
    """eps(mu=1) == 1 exactly, so the pre-registered ladder means the same thing."""
    m = _truth_model()
    for lc in m.lat_centres:
        assert m.evaluate(np.array([1.0]), np.array([lc]))[0][0] == 1.0
    assert CFG.preregistered.eps_unit_at_mu == 1.0
    # A rung on the conditioned contrast is the same multiple of the local
    # quiet Sun as the same rung on a raw frame at disk centre.
    frame = np.full((grid.WORKING_NLAT, grid.WORKING_NLON), 400.0)
    mu = np.ones_like(frame)
    c, _ = condition.conditioned_frame(frame, mu, 400.0, m)
    assert np.allclose(np.nanmedian(c), 1.0)


def test_epsilon_is_held_flat_below_the_fit_domain_and_flagged():
    """preregistered.clv_extrapolation = 'flat', and the flag marks where."""
    assert CFG.preregistered.clv_extrapolation == "flat"
    m = _truth_model()
    m = EfficiencyModel(m.model, m.lat_centres, m.coeffs,
                        np.full_like(m.lat_centres, 0.30), m.scale,
                        m.n_cells, m.rms)
    mu = np.array([0.50, 0.30, 0.20, 0.05])
    eps, extrap = m.evaluate(mu, np.zeros_like(mu))
    assert eps[1] == eps[2] == eps[3], "epsilon must be flat below the edge"
    assert list(extrap) == [False, False, True, True]


def _small_stack(n: int = 40, seed: int = 3):
    """A synthetic (mu, lat, winner) stack, the way stage 1 assembles one."""
    import pandas as pd
    _, frames, mus, winners, qs, _ = _synthetic_frames(n=n, seed=seed)
    mu_e = clv.bin_edges(CFG.photometry["mu_bins"])
    lat_e = clv.bin_edges(CFG.photometry["lat_bins"])
    shards = []
    for i, (f, mu, w, q) in enumerate(zip(frames, mus, winners, qs)):
        d = pd.DataFrame(clv.frame_tracer(f, mu, w, q, mu_edges=mu_e,
                                          lat_edges=lat_e, percentiles=PCTS,
                                          min_pixels=20))
        d["frame_index"] = i
        d["rotation"] = 2100
        shards.append(d)
    st = clv.stack_frames(shards, percentiles=PCTS, min_frames=5,
                          min_pixels=500)
    st["mu_centre"] = clv.bin_centres(mu_e)[st["mu_bin"].to_numpy()]
    st["lat_centre"] = clv.bin_centres(lat_e)[st["lat_bin"].to_numpy()]
    return st


def test_nnls_fit_is_monotone_and_at_least_one():
    """Limb brightening is monotone; an unconstrained cubic was not.

    The real fit, extrapolated to mu = 1 for bands that never see disk centre,
    came back non-monotone in 8 of 12 latitude bands and dipped to 0.874 --
    inventing a darkening near disk centre out of an extrapolation.
    """
    st = _small_stack()
    fit = efficiency.fit_efficiency(st, model="poly3", tracer="p10",
                                    min_frames=5, min_pixels=500)
    assert (fit.coeffs >= 0).all(), "nnls must return non-negative coefficients"
    for lc in fit.lat_centres:
        g = np.linspace(0.0, 1.0, 300)
        e, _ = fit.evaluate(g, np.full_like(g, lc))
        assert (np.diff(e) <= 1e-12).all(), f"epsilon non-monotone at |lat|={lc}"
        assert e.min() >= 1.0 - 1e-9, f"epsilon below 1 at |lat|={lc}"


def test_no_data_is_nan_not_zero_through_conditioning():
    """Hard rule 10 and defect D15 survive the conditioning step."""
    m = _truth_model()
    frame = np.full((grid.WORKING_NLAT, grid.WORKING_NLON), 400.0)
    frame[:, 100:200] = 0.4                        # a D15 sub-floor wedge
    frame[:, 300:320] = np.nan                     # an honest D14 gap
    mu = np.full_like(frame, 0.8)
    c, _ = condition.conditioned_frame(frame, mu, 400.0, m)
    assert np.isnan(c[:, 100:200]).all(), "sub-floor must become NaN, not a low value"
    assert np.isnan(c[:, 300:320]).all()
    assert np.isfinite(c[:, 500]).all()
    # And mu NaN -> contrast NaN, never 0.
    mu2 = mu.copy()
    mu2[:, 600:650] = np.nan
    c2, _ = condition.conditioned_frame(frame, mu2, 400.0, m)
    assert np.isnan(c2[:, 600:650]).all()
    assert not (c2[np.isnan(mu2)] == 0).any()


# ------------------------------------------------------------- H1 and the gate

def test_longitude_profile_floor_must_not_be_applied_to_a_contrast():
    """A DN/s floor on a dimensionless field deletes almost all of it.

    The D15 no-data floor is 10 DN/s.  A conditioned contrast sits near 1, so
    applying the floor to it marks everything but the brightest active-region
    pixels as no-data -- measured, when this was got wrong: 33 to 158 finite
    longitudes out of 900, and a decomposition whose Carrington-fixed rms came
    out seven times the raw one.
    """
    c = np.full((grid.WORKING_NLAT, grid.WORKING_NLON), 0.8)
    c[:, :20] = 2.5
    wrong = decompose.longitude_profile(c, 50.0, apply_floor=True)
    right = decompose.longitude_profile(c, 50.0, apply_floor=False)
    assert np.isfinite(wrong).sum() == 0
    assert np.isfinite(right).all()
    assert np.isclose(np.nanmedian(right), 1.0)


def test_decompose_recovers_known_f_and_g():
    """The H1 separation must recover an injected Carrington/observer split."""
    rng = np.random.default_rng(0)
    nlon, nt = grid.WORKING_NLON, 300
    j = np.arange(nlon) * grid.WORKING_D
    f = 0.10 * np.cos(np.radians(2 * j))
    g = 0.06 * np.cos(np.radians(3 * j))
    shift = rng.uniform(0, 360, nt)
    s = (np.round(shift / grid.WORKING_D).astype(int)) % nlon
    P = 1 + f[None, :] + np.array([np.roll(g, k) for k in s])
    r = decompose.decompose(P, shift, iterations=100)
    assert r["rms_residual"] < 1e-10
    assert abs(r["rms_f"] - f.std()) < 1e-6
    assert abs(r["rms_g"] - g.std()) < 1e-6
    spec = decompose.mode_spectrum(r["g"], 6)
    assert int(np.argmax(spec)) == 2, "m=3 must dominate the observer-locked term"


def test_gate_null_is_quiet_and_injection_is_seen():
    """The gate must not fire on a uniform null and must see a 5% m=3."""
    rng = np.random.default_rng(1)
    rot = np.repeat(np.arange(48), 1200)
    null = gate.gate_statistic(
        gate.profile_by_rotation(rng.uniform(0, 360, rot.size), rot, 72)[0])
    assert null["sigma_poisson"] < 1.0

    x = np.linspace(0, 360, 3601)
    p = 1 + 0.05 * np.cos(np.radians(3 * x))
    inj = rng.choice(x, size=rot.size, p=p / p.sum())
    hit = gate.gate_statistic(gate.profile_by_rotation(inj, rot, 72)[0])
    assert hit["frac_m"] == pytest.approx(0.05, abs=0.01)
    assert hit["sigma_poisson"] > null["sigma_poisson"] * 3


def test_observer_frame_longitude_wraps():
    """phi - L0 must use lon_delta; the seam at 0/360 is not an edge (D12)."""
    rel = gate.observer_frame_longitude(np.array([5.0, 355.0, 180.0]),
                                        np.array([355.0, 5.0, 0.0]))
    assert np.allclose(rel, [10.0, 350.0, 180.0])


def test_detector_is_shared_with_the_smoke_test():
    """One detector, not two: object identity must not have two definitions."""
    import tests.test_smoke_end_to_end as smoke
    assert smoke._detect is baseline.detect


def test_object_table_longitude_is_circular():
    """A seam-straddling object must not be placed on the far side of the Sun."""
    labels = np.zeros((grid.WORKING_NLAT, grid.WORKING_NLON), dtype=int)
    row = grid.WORKING_NLAT // 2
    labels[row - 2:row + 2, :10] = 1
    labels[row - 2:row + 2, -10:] = 1
    t = baseline.object_table(labels, [100.0])
    assert t["lon"][0] < 5 or t["lon"][0] > 355, (
        f"circular centroid landed at {t['lon'][0]:.1f} deg")


# ----------------------------------------------------------------- plumbing

def test_photometry_sections_do_not_restale_earlier_work():
    """W3's config additions must not invalidate W1's or W2's products.

    This is hard rule 12's whole point, and W3 is the first stage to collect
    on it.  ``preregistered`` is named leaf by leaf precisely so that adding
    the gate's pre-registration does not mark 2928 ingested frames stale.
    """
    from stereo_butterflai.config import GEOMETRY_SECTIONS, INGEST_SECTIONS
    raw = dict(CFG.raw)
    before = (section_hash(raw, INGEST_SECTIONS),
              section_hash(raw, GEOMETRY_SECTIONS))
    raw["preregistered"] = dict(raw["preregistered"])
    raw["preregistered"]["gate_max_sigma"] = 2.5
    raw["photometry"] = dict(raw["photometry"])
    raw["photometry"]["gate_lon_bins"] = 36
    after = (section_hash(raw, INGEST_SECTIONS),
             section_hash(raw, GEOMETRY_SECTIONS))
    assert before == after, "a W3 config edit made W1/W2 products look stale"
    assert section_hash(raw, PHOTOMETRY_SECTIONS) != section_hash(
        CFG.raw, PHOTOMETRY_SECTIONS), "a W3 edit must invalidate W3's own work"


def test_rotation_laws_are_not_a_photometry_dependency():
    """Changing a W5 rotation law must not restale a fitted epsilon."""
    raw = dict(CFG.raw)
    before = section_hash(raw, PHOTOMETRY_SECTIONS)
    raw["preregistered"] = dict(raw["preregistered"])
    raw["preregistered"]["reference_rotation"] = "snodgrass"
    assert section_hash(raw, PHOTOMETRY_SECTIONS) == before


def test_pipelines_do_not_choose_their_own_work_hash():
    """The W2 defect, structurally prevented.

    W2 lost a whole frame manifest because the writer and the reader computed
    the work hash at their own call sites and disagreed; the pipeline reported
    success over an empty product and nothing raised.  The fix was to make the
    correct hash the only one available.  A guard that cannot fail on the bug
    it was written for is not a guard, so this one reads the call sites.
    """
    from pathlib import Path
    root = Path(__file__).resolve().parent.parent / "pipelines"
    for name in ("measure_clv.py", "fit_efficiency.py", "condition_cube.py",
                 "test_h1.py"):
        src = (root / name).read_text()
        assert "section_hash(" not in src, (
            f"{name} computes a section hash itself; it must call "
            "_w3_common.work_hash(), which has the only definition")
        assert "work_hash()" in src
    # W3b keys on its own section set, which adds
    # preregistered.second_attempt -- a dotted leaf, so adding a constant for
    # a LATER workstream still cannot restamp it (hard rule 12).
    for name in ("measure_clv_quantiles.py", "test_h1_q.py"):
        src = (root / name).read_text()
        assert "section_hash(" not in src, (
            f"{name} computes a section hash itself; it must call "
            "_w3_common.work_hash_q(), which has the only definition")
        assert "work_hash_q()" in src


def test_the_second_attempt_keys_on_its_own_hash_not_w3s():
    """A W3b run must not be able to declare W3's finished products stale."""
    import sys
    from pathlib import Path
    root = Path(__file__).resolve().parent.parent
    sys.path.insert(0, str(root / "pipelines"))
    from _w3_common import work_hash, work_hash_q
    assert work_hash() != work_hash_q()
    from stereo_butterflai.config import (PHOTOMETRY_SECTIONS,
                                          PHOTOMETRY_Q_SECTIONS)
    assert set(PHOTOMETRY_SECTIONS) < set(PHOTOMETRY_Q_SECTIONS)
    assert "preregistered.second_attempt" in PHOTOMETRY_Q_SECTIONS
    assert "preregistered" not in PHOTOMETRY_Q_SECTIONS


def test_no_gpu_import_and_no_cpu_count():
    from pathlib import Path
    root = Path(__file__).resolve().parent.parent
    for p in list((root / "stereo_butterflai").rglob("*.py")) + \
             list((root / "pipelines").glob("*.py")):
        src = p.read_text()
        # resources.py is the ONE place os.cpu_count() may appear: it is the
        # module hard rule 4 exists to route everything else through.
        bads = ("import cuml", "import cupy", "import torch", "import jax")
        if p.name != "resources.py":
            bads = bads + ("cpu_count()",)
        for bad in bads:
            assert bad not in src, f"{p.name} contains {bad!r}"
        continue


def test_aft_a_refuses_a_model_that_is_not_in_the_aft_form():
    """The AFT coefficient is only defined for an AFT-form fit.

    On the real stack the chosen cubic's first coefficient reads 0.317 at the
    equator against a true AFT-form 0.683, and exactly 0.000 polewards of
    |lat| 40 for bands whose limb brightening is real -- a wrong number that
    looks like agreement with the published 0.36.  It was written into a
    product manifest once; this makes that a crash.
    """
    st = _small_stack()
    kw = dict(tracer="p10", min_pixels=500, min_frames=5)
    aft = efficiency.fit_efficiency(st, model="aft", **kw)
    cubic = efficiency.fit_efficiency(st, model="poly3", **kw)

    assert np.isfinite(efficiency.aft_a(aft, 0.0))
    with pytest.raises(ValueError, match="AFT-form"):
        efficiency.aft_a(cubic, 0.0)
    # the other quantity is still available, under its own name
    assert np.isfinite(efficiency.slope_at_disk_centre(cubic, 0.0))
