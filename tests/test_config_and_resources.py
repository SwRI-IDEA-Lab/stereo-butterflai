"""Config validation, pre-registration, provenance, and the shared-machine caps."""

from __future__ import annotations

import os

import pytest
import yaml

from stereo_butterflai import resources
from stereo_butterflai.config import CONFIG_PATH, config_hash, load_config


# ------------------------------------------------------------------ config

def test_loads_and_science_window_is_the_zero_gap_era():
    c = load_config()
    s = c.era["science"]
    # The end is 2014-08-18, not the 2014-09-30 W0 carried from the PNG-era
    # coverage measurement: the FITS archive has NO files between 2014-08-18
    # and 2015-11-03.  Measured from the archive listing in W1 (defect D13).
    assert (s.start.isoformat(), s.end.isoformat()) == ("2011-02-01", "2014-08-18")
    assert s.longitude_gap == 0.0 and not s.requires_mask
    # Every other era needs a coverage mask.
    for name in ("ramp_in", "two_observer"):
        assert c.era[name].requires_mask, name


def test_header_wcs_is_never_trusted():
    assert load_config().grid["trust_header_wcs"] is False


def test_rejects_a_config_that_trusts_the_wcs(tmp_path):
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    raw["grid"]["trust_header_wcs"] = True
    p = tmp_path / "bad.yaml"
    p.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match="trust_header_wcs"):
        load_config(p, reload=True)


def test_rejects_a_config_that_breaches_the_shared_machine_cap(tmp_path):
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    raw["resources"]["max_workers"] = 64
    p = tmp_path / "greedy.yaml"
    p.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match="shared-machine cap"):
        load_config(p, reload=True)


def test_rejects_a_config_that_turns_on_the_gpu(tmp_path):
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    raw["resources"]["use_gpu"] = True
    p = tmp_path / "gpu.yaml"
    p.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match="use_gpu"):
        load_config(p, reload=True)


def test_data_paths_resolve_onto_d0_not_home():
    """/home has <10 GB free.  Data must never land there."""
    c = load_config()
    for key in ("raw_fits", "cubes", "catalog"):
        p = str(c.path(key))
        assert not p.startswith("/home/"), (key, p)
        assert p.startswith("/d0/"), (key, p)


def test_data_root_env_override(monkeypatch, tmp_path):
    monkeypatch.setenv("STEREO_BFLY_DATA", str(tmp_path))
    assert str(load_config().path("cubes")).startswith(str(tmp_path))


# ---------------------------------------------------------- pre-registration

def test_preregistered_ladder_matches_the_measured_values():
    p = load_config().preregistered
    assert p.threshold_ladder == (1.6, 1.9, 2.2)
    assert p.min_area_deg2 == (4.0, 15.0)


def test_rotation_laws_are_preregistered_and_plural():
    """Used for PREDICTION in the tracker only -- never fitted to these data."""
    p = load_config().preregistered
    assert len(p.rotation_laws) >= 3, "W5 must report sensitivity across >=3 laws"
    assert p.reference_rotation in p.rotation_laws


def test_rotation_coefficients_come_from_sunpy_not_from_memory():
    """Pins the deg/day values so a sunpy change is caught, with no transcription."""
    import astropy.units as u
    from sunpy.sun.models import differential_rotation as dr

    expected = {"howard": 14.3263, "snodgrass": 14.1135,
                "allen": 14.4400, "rigid": 14.1844}
    for name in load_config().preregistered.rotation_laws:
        got = dr(1 * u.day, 0 * u.deg, model=name).to_value(u.deg)
        assert got == pytest.approx(expected[name], abs=1e-3), name


def test_config_hash_changes_when_prereg_changes(tmp_path):
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    before = config_hash(raw)
    raw["preregistered"]["threshold_ladder"] = [1.6, 1.9, 2.2, 2.5]
    assert config_hash(raw) != before


def test_config_hash_is_insensitive_to_key_order():
    raw = yaml.safe_load(CONFIG_PATH.read_text())
    shuffled = dict(reversed(list(raw.items())))
    assert config_hash(raw) == config_hash(shuffled)


# -------------------------------------------------------------- resources

def test_worker_count_respects_the_two_thirds_cap():
    n = resources.worker_count()
    assert 1 <= n <= load_config().resources.max_workers
    assert n <= len(os.sched_getaffinity(0))
    assert n <= (64 * 2) // 3


def test_worker_count_honours_a_smaller_request():
    assert resources.worker_count(4) == 4
    assert resources.worker_count(10_000) == resources.worker_count()


def test_thread_env_bounds_every_blas_backend():
    """Pool size alone bounds nothing: BLAS threads multiply inside each worker."""
    env = resources.thread_env(1)
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        assert env[var] == "1", var


def test_memory_guard_refuses_a_breach():
    with pytest.raises(MemoryError, match="configured cap"):
        with resources.memory_guard(resources.memory_cap_gb() + 1):
            pass
    with resources.memory_guard(0.5):
        pass


def test_gpu_is_off():
    assert resources.use_gpu() is False


def test_budget_line_is_printable():
    line = resources.budget_line()
    assert "workers=" in line and "gpu=off" in line


# -------------------------------------------------------------- provenance

def test_manifest_roundtrip(tmp_path):
    from stereo_butterflai.provenance import build_manifest, read_manifest, write_manifest
    m = build_manifest(step="W0", outputs=[tmp_path / "x.zarr"], params={"k": 1})
    p = write_manifest(tmp_path / "x.manifest.json", m)
    back = read_manifest(p)
    assert back["step"] == "W0"
    assert back["config_hash"] == m["config_hash"]
    assert back["preregistered"]["threshold_ladder"] == [1.6, 1.9, 2.2]
    assert "commit" in back["git"]
