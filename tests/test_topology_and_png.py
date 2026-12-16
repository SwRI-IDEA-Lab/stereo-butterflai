"""The splitting-signal diagnostic's three modules.

These guard the properties the probe's conclusions rest on, not the code's
shape:

* a saddle measured across the 0/360 seam is found, and is NOT found when
  wrapping is switched off -- defect D12's symptom, made visible;
* two seeds in one basin get persistence **0**, not an invented separation;
* the PNG palette inversion is exact and REFUSES a non-monotone table rather
  than scrambling the intensity order everything else depends on;
* PNG index 0 is no-coverage, not darkness (defect D29's lesson, in a second
  file);
* the temporal statistics are monotone-invariant, which is the only reason
  a byte-scaled 6-hour series and a calibrated 12-hour one can share a table.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from stereo_butterflai import grid
from stereo_butterflai.detect import apertures as A
from stereo_butterflai.detect import topology as T
from stereo_butterflai.geometry import png_markers as pm
from stereo_butterflai.io import png_map as P


# ------------------------------------------------------------- fixtures

def _two_peaks(nlat=40, nlon=60, c1=20, c2=40, a1=10.0, a2=8.0, s=4.0,
               wrapped=False):
    y, x = np.mgrid[0:nlat, 0:nlon]
    def g(r, c, a):
        dc = (np.minimum(np.abs(x - c), nlon - np.abs(x - c)) if wrapped
              else x - c)
        return a * np.exp(-(((y - r) ** 2 + dc ** 2) / (2 * s * s)))
    f = g(20, c1, a1) + g(20, c2, a2) + 1.0
    return f, f > 1.5


# -------------------------------------------------------------- topology

def test_the_saddle_is_the_value_on_the_ridge_between_the_two_peaks():
    f, mask = _two_peaks()
    res = T.analyse(f, mask, [(20, 20), (20, 40)])
    pr = res.pair(0, 1, f)
    assert pr["bottleneck_peak"] == pytest.approx(float(f[20, 30]), rel=1e-6)
    assert pr["persistence"] == pytest.approx(
        min(pr["peak_a_value"], pr["peak_b_value"]) - float(f[20, 30]),
        rel=1e-6)
    assert not pr["same_peak"]


def test_a_saddle_across_the_seam_is_found_and_is_lost_without_wrapping():
    """Defect D12, as a measurement rather than a warning.

    The two peaks sit at columns 55 and 5 of 60, which is 10 cells apart the
    short way and 50 the long way.  With wrapping they are one object with a
    shallow saddle; without it they are not connected at all.
    """
    f, mask = _two_peaks(c1=55, c2=5, wrapped=True)
    wrapped = T.analyse(f, mask, [(20, 55), (20, 5)], wrap=True).pair(0, 1, f)
    cut = T.analyse(f, mask, [(20, 55), (20, 5)], wrap=False).pair(0, 1, f)
    assert np.isfinite(wrapped["bottleneck_peak"])
    assert wrapped["persistence"] > 0
    assert not np.isfinite(cut["bottleneck_peak"]), \
        "without wrapping the seam cuts the object and no saddle exists"


def test_two_seeds_in_one_basin_have_persistence_zero_not_a_saddle():
    """A separation that is not there must read 0, never a small number."""
    f, mask = _two_peaks()
    pr = T.analyse(f, mask, [(20, 20), (21, 21)]).pair(0, 1, f)
    assert pr["same_peak"]
    assert pr["persistence"] == 0.0


def test_a_seed_off_its_own_peak_still_resolves_to_that_peak():
    """A KMAS group position is a sunspot centroid, not an EUV maximum."""
    f, mask = _two_peaks()
    res = T.analyse(f, mask, [(23, 23), (20, 40)])
    assert divmod(res.owner[0], f.shape[1]) == (20, 20)


def test_topology_is_invariant_under_a_monotone_rescaling():
    """The property that lets the 8-bit PNG channels be compared at all.

    Saddle LOCATION, peak ORDERING and which pairs are separable survive any
    monotone transform; the persistence MAGNITUDE does not, which is why the
    probe quotes a within-frame percentile for the PNG arms.
    """
    f, mask = _two_peaks()
    g = np.sqrt(f)                       # strictly increasing
    a = T.analyse(f, mask, [(20, 20), (20, 40)])
    b = T.analyse(g, mask, [(20, 20), (20, 40)])
    assert a.owner == b.owner
    assert len(a.maxima) == len(b.maxima)
    pa, pb = a.pair(0, 1, f), b.pair(0, 1, g)
    assert pa["same_peak"] == pb["same_peak"]
    assert T.percentile_of(pa["bottleneck_peak"], f, mask) == pytest.approx(
        T.percentile_of(pb["bottleneck_peak"], g, mask), abs=1e-9)


def test_nan_inside_a_footprint_is_not_a_saddle():
    """Hard rule 10: no data is not darkness.

    A NaN hole between two peaks must disconnect them, not supply a very deep
    saddle that reads as a clean separation.
    """
    f, mask = _two_peaks()
    f = f.copy()
    f[:, 29:32] = np.nan
    pr = T.analyse(f, mask, [(20, 20), (20, 40)]).pair(0, 1, f)
    assert not np.isfinite(pr["bottleneck_peak"])


def test_an_empty_footprint_returns_nothing_rather_than_raising():
    f, _ = _two_peaks()
    res = T.analyse(f, np.zeros_like(f, dtype=bool), [(20, 20)])
    assert res.n_pixels == 0 and res.maxima == []


# -------------------------------------------------------------- png_map

def _fake_panel(index: np.ndarray) -> np.ndarray:
    """Render an index map through a monotone heat ramp, as the archive does."""
    n = 256
    ramp = np.zeros((n, 3), dtype=np.uint8)
    ramp[:, 0] = np.clip(np.arange(n) * 3, 0, 255)
    ramp[:, 1] = np.clip(np.arange(n) * 3 - 255, 0, 255)
    ramp[:, 2] = np.clip(np.arange(n) * 3 - 510, 0, 255)
    return ramp[index]


def test_the_palette_inverts_exactly():
    rng = np.random.default_rng(0)
    idx = rng.integers(1, 255, size=(40, 60)).astype(np.int32)
    idx[0, 0] = 1                                  # keep level 1 present
    got, n = P._invert_palette(_fake_panel(idx))
    # The recovered index is a RANK, so it equals the true index up to the
    # relabelling of whichever levels happen to be present.
    order_true = np.unique(idx)
    remap = {v: i for i, v in enumerate(order_true)}
    assert (got == np.vectorize(remap.get)(idx)).all()
    assert n == order_true.size


def test_a_non_monotone_colour_table_is_refused_not_sorted_anyway():
    """Scrambling the intensity order would invalidate every saddle."""
    panel = np.zeros((4, 4, 3), dtype=np.uint8)
    panel[0, 0] = (10, 200, 10)
    panel[0, 1] = (20, 5, 20)            # brighter sum? no -- breaks channel order
    panel[0, 2] = (30, 100, 30)
    with pytest.raises(ValueError, match="not monotone"):
        P._invert_palette(panel)


def test_png_index_zero_is_no_coverage_and_becomes_nan(tmp_path):
    """Defect D29's lesson in a second file: a sentinel wearing a valid value."""
    from PIL import Image

    h = pm.PANEL[1] + 10
    w = pm.PANEL[3] + 10
    idx = np.full((h, w), 100, dtype=np.int32)
    r0, r1, c0, c1 = pm.PANEL
    idx[r0:r0 + 5, c0:c0 + 5] = 0                 # a no-coverage wedge
    img = _fake_panel(idx)
    img[r0 + 10:r0 + 12, c0 + 10:c0 + 12] = 255   # annotation
    p = tmp_path / "m360_20120101_000000_195.png"
    Image.fromarray(img, mode="RGB").save(p)

    d = P.decode(p)
    assert d.wavelength == 195
    assert str(d.t_obs) == "2012-01-01 00:00:00+00:00"
    assert np.isnan(d.index[:5, :5]).all(), "index 0 must be NaN, not dark"
    assert d.frac_no_coverage > 0
    assert np.isnan(d.index[10:12, 10:12]).all(), "annotation must be NaN"


def test_parse_png_name_refuses_anything_else():
    with pytest.raises(ValueError):
        P.parse_png_name("20120101_000000_195.fts")


def test_resampling_to_the_working_grid_keeps_the_value_set():
    """Nearest neighbour: an interpolated level is an invented saddle."""
    rng = np.random.default_rng(1)
    panel = rng.integers(1, 255, size=(pm.PANEL[1] - pm.PANEL[0],
                                       pm.PANEL[3] - pm.PANEL[2])
                         ).astype(float)
    out = P.to_working_grid(panel)
    assert out.shape == (grid.WORKING_NLAT, grid.WORKING_NLON)
    seen = np.unique(out[np.isfinite(out)])
    assert set(seen.tolist()) <= set(np.unique(panel).tolist())


def test_sample_at_agrees_with_the_resampled_grid():
    rng = np.random.default_rng(2)
    panel = rng.integers(1, 255, size=(pm.PANEL[1] - pm.PANEL[0],
                                       pm.PANEL[3] - pm.PANEL[2])
                         ).astype(float)
    full = P.to_working_grid(panel)
    lat, lon = grid.working_lat(), grid.working_lon()
    for j, i in ((100, 10), (225, 450), (300, 899)):
        assert P.sample_at(panel, lon[i], lat[j])[0] == full[j, i]


# ------------------------------------------------------------- apertures

def test_an_aperture_is_a_disc_on_the_sun_not_a_box_on_the_array():
    """A fixed-degree longitude box is physically wider at the equator."""
    eq = A.aperture_mask(100.0, 0.0, 2.0)
    hi = A.aperture_mask(100.0, 60.0, 2.0)
    # Same physical radius: the high-latitude aperture spans MORE columns.
    cols_eq = eq.any(axis=0).sum()
    cols_hi = hi.any(axis=0).sum()
    assert cols_hi > cols_eq


def test_an_aperture_wraps_across_the_seam():
    m = A.aperture_mask(0.5, 0.0, 2.0)
    assert m[:, :5].any() and m[:, -5:].any(), "the aperture must span 0/360"


def test_regressing_out_mu_removes_a_pure_geometric_ramp():
    mu = np.linspace(0.3, 1.0, 20)
    y = 2.0 + 3.0 * mu
    assert np.nanmax(np.abs(A.regress_out(y, mu))) < 1e-9


def test_the_common_mode_leaves_the_departure_from_the_envelope():
    t = np.arange(20, dtype=float)
    shared = 0.05 * t
    a = shared + np.where(t > 10, 0.5 * (t - 10), 0.0)   # one rises
    b = shared.copy()                                     # the other does not
    res = A.remove_common_mode(np.vstack([a, b]))
    assert res[0, :10] == pytest.approx(res[1, :10], abs=1e-12)
    assert res[0, -1] > res[1, -1], "the riser must survive the common mode"


def test_decorrelation_is_monotone_invariant():
    """The property that lets a byte-scaled PNG series share Arm B's table."""
    rng = np.random.default_rng(3)
    a = rng.normal(size=30) + 5
    b = rng.normal(size=30) + 5
    straight = A.decorrelation(a, b)
    warped = A.decorrelation(np.exp(a / 3), np.sqrt(b))
    assert straight["rho"] == pytest.approx(warped["rho"], abs=1e-12)
    assert straight["n"] == 30


def test_decorrelation_refuses_to_report_from_too_few_epochs():
    assert A.decorrelation([1.0, 2.0, 3.0], [1.0, 2.0, 3.0])["n"] == 3
    assert np.isnan(A.decorrelation([1.0, 2.0, 3.0], [1.0, 2.0, 3.0])["rho"])


def test_growth_metrics_use_fraction_of_own_peak():
    """The shape OUTLINE section 7 pre-registered, reused deliberately."""
    t = np.arange(0, 10, 0.5)
    y = np.where(t < 3, 1.0, np.minimum(1.0 + (t - 3), 5.0))
    g = A.growth_metrics(t, y)
    assert g["t_peak"] >= 7.0
    assert g["t_min"] == pytest.approx(0.0)
    # half of (5 - 1) above 1 is 3.0, first reached at t = 5
    assert g["t_half"] == pytest.approx(5.0)
    assert g["rise_rate"] > 0


def test_a_series_that_only_falls_has_no_rise():
    t = np.arange(10, dtype=float)
    g = A.growth_metrics(t, 10.0 - t)
    assert np.isnan(g["t_half"]) and np.isnan(g["rise_rate"])


def test_transient_fraction_counts_lone_spikes_not_sustained_rises():
    """A flare is one frame; an emergence is several.  They must not score alike."""
    rng = np.random.default_rng(4)
    base = 1.0 + 0.01 * rng.normal(size=40)
    spike = base.copy()
    spike[20] = 50.0
    rise = base.copy()
    rise[20:] += 50.0
    assert A.transient_fraction(spike) == pytest.approx(1 / 40)
    assert A.transient_fraction(rise) == 0.0, \
        "a sustained rise is not a transient, however large"


def test_a_flat_series_with_one_spike_does_not_report_zero_transients():
    """The degenerate case, pinned because it fails in the REASSURING direction.

    A series that is constant except for one excursion has MAD exactly 0, so
    any scale-based test has nothing to divide by.  Returning 0.0 there would
    report "no transients" for a series that is one transient -- defect D30's
    shape, and the reason the fallback exists.
    """
    flat = np.ones(40)
    flat[20] = 50.0
    assert A.transient_fraction(flat) == pytest.approx(1 / 40)


def test_two_seeds_on_one_pixel_are_both_kept():
    """Coincident seeds must not silently lose one another.

    At 0.4 deg/px a control point drawn inside a small footprint lands on its
    own group pixel often enough to matter, and the first implementation
    indexed seeds by pixel with a plain dict, so the earlier seed was
    overwritten: no owning peak, no bottleneck, and a NaN that reads as
    "these two were never connected" when they are the SAME PIXEL.  It cost
    24 of 169 pair-epochs in the splitting probe's first pass, all of them in
    the one track set whose footprints are smallest -- wrong, and wrong in
    the reassuring direction, which is defect D30's shape.
    """
    f = np.zeros((20, 20))
    f[5, 5] = 10.0
    f[5, 15] = 9.0
    f[5, 10] = 3.0                      # the bridge between the two peaks
    f[5, 6:10] = 5.0
    f[5, 11:15] = 5.0
    res = T.analyse(f, np.ones_like(f, bool), [(5, 5), (5, 15), (5, 5)],
                    wrap=False)
    assert res.owner.get(0) is not None, "the first seed was dropped"
    assert res.owner.get(2) is not None
    assert res.owner[0] == res.owner[2], \
        "two seeds on one pixel must share an owning peak"
    # 0 and 2 are the same pixel: there is no ground between a pixel and
    # itself, so their bottleneck is that pixel's own value.
    assert res.bottleneck[(0, 2)] == pytest.approx(f[5, 5])
    # and the real pair still measures the real saddle
    assert res.bottleneck[(0, 1)] == pytest.approx(3.0)
    assert res.bottleneck[(1, 2)] == pytest.approx(3.0)


# ------------------------------------- what the probe may and may not do

PIPE = Path(__file__).resolve().parent.parent / "pipelines"
PROBE = ["probe_splitting_signals.py", "probe_splitting_channels.py",
         "harvest_pngs.py", "verify_pngs.py", "make_splitting_figures.py",
         "_w6b_common.py"]


def test_two_apertures_have_equal_and_opposite_common_mode_residuals():
    """Defect D32, pinned as arithmetic rather than as a warning.

    With exactly two series the across-aperture median IS their mean, so the
    residuals are equal and opposite and their rank correlation is -1 for
    every input.  Arm B therefore does NOT report it, and this test is here
    so that a future edit reinstating it fails loudly.
    """
    rng = np.random.default_rng(7)
    a = rng.normal(size=30)
    b = rng.normal(size=30)
    res = A.remove_common_mode(np.vstack([a, b]))
    assert np.allclose(res[0], -res[1]), \
        "two-aperture residuals must be equal and opposite"
    assert A.decorrelation(res[0], res[1])["rho"] == pytest.approx(-1.0)


def test_the_probe_registers_nothing_and_so_keys_on_nothing():
    """A stage nothing reads keys on nothing (hard rule 12, read backwards).

    If the probe grew a work hash it could declare a W4 shard, a W5 track or
    a W6 link stale, and a diagnostic must never be able to do that.
    """
    src = (PIPE / "_w6b_common.py").read_text()
    for banned in ("work_hash", "section_hash", "append_ledger"):
        assert banned not in src, \
            f"_w6b_common.py must not define or use {banned}"


def test_the_probe_says_in_its_own_source_that_it_selects_nothing():
    """Hard rule 8 and decision D4, visible to whoever opens the file."""
    for name in ("probe_splitting_signals.py", "probe_splitting_channels.py"):
        src = (PIPE / name).read_text().lower()
        assert "selects nothing" in src, f"{name} must say so"
        assert "pre-registered" in src or "pre-registration" in src


def test_the_probe_touches_no_shared_machine_rule():
    """No cpu_count, no GPU import, no hard-coded catalogue filename."""
    for name in PROBE:
        src = (PIPE / name).read_text()
        assert "cpu_count()" not in src, f"{name}: hard rule 4"
        for gpu in ("import cupy", "import cuml", "import torch",
                    "import jax"):
            assert gpu not in src, f"{name}: hard rule 5"
        assert "detections_w4" not in src, \
            f"{name}: read the catalogue through tracking_catalogue()"


def test_171_is_absent_from_what_the_archive_serves():
    """It is listed in CHANNELS and NOT in SERVED, and that is deliberate.

    euvi_aia/171/ is a 404.  The rung has to be visibly absent rather than
    silently missing, or a reader comparing this with an AIA study will
    assume the comparison covers 1.0 MK.
    """
    assert 171 in P.CHANNELS
    assert 171 not in P.SERVED
    assert P.SERVED == (304, 195, 284)
    import sys
    sys.path.insert(0, str(PIPE))
    import _w6b_common as C
    assert 171 not in C.png_channels
    assert set(C.png_channel_mk) == set(C.png_channels)


def test_the_packed_palette_inversion_matches_the_literal_one():
    """The int32 packing is an OPTIMISATION and must change no answer.

    `np.unique(axis=0)` over half a million RGB rows is a lexsort of a
    record view and costs ~0.37 s a frame; packing the triple into one
    int32 and taking a 1-D unique costs ~0.02 s, which is the difference
    between verifying the whole mirror in minutes and in hours.  It is exact
    for 8-bit channels, and this test is what says so rather than the
    comment that claims it.
    """
    rng = np.random.default_rng(11)
    lut = np.cumsum(rng.integers(0, 4, size=(60, 3)), axis=0).astype(np.int16)
    img = lut[rng.integers(0, 60, size=(40, 55))]
    idx, n = P._invert_palette(img)

    flat = img.reshape(-1, 3).astype(np.int16)
    cols, inv = np.unique(flat, axis=0, return_inverse=True)
    order = np.argsort(cols.sum(axis=1), kind="stable")
    rank = np.empty(len(cols), dtype=np.int32)
    rank[order] = np.arange(len(cols), dtype=np.int32)
    assert np.array_equal(idx, rank[inv].reshape(img.shape[:2]))
    assert n == len(cols)


def test_the_png_ledger_is_written_in_the_shape_read_ledger_READS():
    """A ledger nothing can read is not a resume point.

    `runstate.read_ledger` keys on `row["path"]` and drops any row whose
    `ok` is falsy.  The first version of the PNG mirror wrote `name` and
    `status` instead, so 11 826 rows came back as zero and the advertised
    resume mechanism was dead -- invisible only because the fetcher also
    re-decodes whatever is already on disk, so the fallback covered for it.
    This asserts the writer and the reader agree, on a real round trip.
    """
    import tempfile

    from stereo_butterflai import runstate

    with tempfile.TemporaryDirectory() as d:
        led = Path(d) / "ledger.jsonl"
        runstate.append_ledger(led, {"path": "m360_20110101_000000_304.png",
                                     "ok": True, "status": "done",
                                     "bytes": 1, "sha256": "abc"})
        back = runstate.read_ledger(led)
        assert set(back) == {"m360_20110101_000000_304.png"}
        assert back["m360_20110101_000000_304.png"]["sha256"] == "abc"

    src = (PIPE / "harvest_pngs.py").read_text()
    assert '"path": res["name"]' in src and '"ok": True' in src, \
        "harvest_pngs must write the fields read_ledger reads"


def test_check_png_returns_two_values_by_default_and_three_when_asked():
    """The decode is the expensive thing; it must be paid for once.

    `verify_pngs` decodes the whole mirror, and the coverage table measures
    the same frames.  Running them separately is 15 536 decodes twice, and
    the second pass lived in a scratchpad script -- a number nobody could
    reproduce from the repo.  `check_png` now hands its decoded frame back
    on request.  The arity is pinned here because a caller that forgets the
    flag would unpack a 3-tuple into two names and fail far from the cause.
    """
    import harvest_pngs as HP

    missing = Path("/nonexistent/m360_20110101_000000_304.png")

    two = HP.check_png(missing)
    assert len(two) == 2 and two[0] is False

    three = HP.check_png(missing, want_decoded=True)
    assert len(three) == 3
    assert three[0] is False and three[2] is None, \
        "a failed decode has no frame to hand back"

    src = (PIPE / "verify_pngs.py").read_text()
    assert "want_decoded=True" in src, \
        "verify_pngs must reuse the decode it already paid for"
    assert "not a.sample" in src, \
        "a SAMPLED pass must not overwrite the whole-mirror coverage table"


# ------------------------------------------------ Arm B at a 6-hour cadence

def test_the_aperture_coverage_floor_refuses_a_half_observed_aperture():
    """A median over whichever half was observed is a gap's edge, not a level.

    377 PNG frames carry a no-coverage wedge above 10%.  An aperture lying
    across one still has finite cells, so the old rule -- any finite cell
    answers -- returns the median of the covered side and nothing marks it.
    That is D15's shape: a missing observer every guard passes.  The default
    stays 0 so the published 12-hour numbers do not move; the PNG arm passes
    0.5.
    """
    field = np.full((grid.working_lat().size, grid.working_lon().size), 5.0)
    m = A.aperture_mask(100.0, 0.0, 1.0)
    rows, cols = np.nonzero(m)
    half = rows < np.median(rows)              # blank the top half
    field[rows[half], cols[half]] = np.nan

    assert np.isfinite(A.aperture_stat(field, 100.0, 0.0)), \
        "the default must keep answering: it is what the FITS arm measured"
    assert np.isnan(A.aperture_stat(field, 100.0, 0.0, min_cover=0.9)), \
        "a floor above the covered fraction must refuse the aperture"
    assert np.isfinite(A.aperture_stat(field, 100.0, 0.0, min_cover=0.1))


def test_a_percentile_series_is_invariant_to_a_per_frame_byte_scaling():
    """The one property that lets a PNG series be read at all.

    Each PNG frame is byte-scaled by its own unknown monotone map, so a raw
    index series is not comparable across epochs.  The WITHIN-FRAME rank is:
    apply any monotone map per frame and the rank series is unchanged.  Arm B
    at 6 h rests on exactly this, so it is asserted rather than assumed.
    """
    rng = np.random.default_rng(7)
    raw = rng.normal(size=(12, 400))                       # 12 frames
    scaled = np.empty_like(raw)
    for i in range(raw.shape[0]):                          # a DIFFERENT
        a, b = 1.0 + 3.0 * rng.random(), rng.normal()      # monotone map
        scaled[i] = np.expm1(a * raw[i] + b)               # per frame

    def ranks(x):
        v = np.sort(x)
        return 100.0 * np.searchsorted(v, x, side="right") / x.size

    r_raw = np.vstack([ranks(r) for r in raw])
    r_scaled = np.vstack([ranks(r) for r in scaled])
    assert np.allclose(r_raw, r_scaled), \
        "a within-frame percentile must survive a per-frame monotone rescale"

    # and the series statistic built on it is unchanged too
    assert np.isclose(A.decorrelation(r_raw[:, 0], r_raw[:, 1])["rho"],
                      A.decorrelation(r_scaled[:, 0], r_scaled[:, 1])["rho"])


def test_the_cadence_probe_reuses_arm_b_rather_than_reimplementing_it():
    """A cadence comparison must differ in cadence and in nothing else.

    If the 6-hour arm had its own copy of the estimator, a difference in the
    answer could be a difference in code and no reader could tell which.  The
    probe imports ``arm_b`` and the run builder from the published module;
    this parses the source to prove it, the way ``verify_w5.py`` check 14
    proves ``rotation.py`` does not import ``drift.py``.
    """
    src = (PIPE / "probe_splitting_cadence.py").read_text()
    assert "import probe_splitting_signals as PS" in src
    assert "PS.arm_b(" in src and "PS.build_plan(" in src
    assert "def arm_b" not in src, \
        "the cadence probe must not define its own Arm B"
    for forbidden in ("drift.py", "drift_mu.py", "predict_lon"):
        assert forbidden not in src, \
            f"no rotation law may enter this probe ({forbidden})"
    assert "selects_nothing" in src and "registers_nothing" in src


def test_the_cadence_probe_states_its_gate_before_it_runs():
    """The floors are constants, not something computed from the result."""
    import probe_splitting_cadence as C

    assert C.GATE_MIN_RHO == 0.60 and C.GATE_MIN_ORDER_AGREE == 0.80, \
        "the floors are Arm D's, reused so they stay floors"
    g = C.run_gate(__import__("pandas").DataFrame(columns=["run_key", "pos",
                                                           "y_a", "y_b"]),
                   __import__("pandas").DataFrame(columns=["run_key", "pos",
                                                           "y_a", "y_b"]),
                   __import__("pandas").DataFrame(columns=["pos", "t_obs"]),
                   __import__("pandas").DataFrame(columns=["pos", "t_obs"]))
    assert g["pass"] is False and g["n"] == 0, \
        "an empty comparison is UNDECIDED, never a pass"


def test_decimation_keeps_one_epoch_per_twelve_hour_slot():
    """png12 must be png6 decimated, not a second fetch.

    Holding the product, the palette, the aperture and the estimator fixed is
    what makes the png6/png12 difference a CADENCE difference.  The decimator
    is the only place that could break it.
    """
    import pandas as pd

    import probe_splitting_cadence as C

    t = pd.date_range("2012-01-01", periods=16, freq="6h", tz="UTC")
    fr = pd.DataFrame({"pos": np.arange(len(t)), "t_obs": t,
                       "t_days": np.arange(len(t)) * 0.25})
    out = C.decimate(fr)
    hours = pd.to_datetime(out.t_obs, utc=True).dt.hour.unique()
    assert set(hours) <= {0, 12}, f"kept {sorted(hours)}, not 00/12 UT"
    assert len(out) == 8, f"{len(out)} epochs from 16, expected 8"
    assert set(out.pos) <= set(fr.pos), "decimation must SELECT, never create"
