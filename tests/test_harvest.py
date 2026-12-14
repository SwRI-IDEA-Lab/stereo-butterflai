"""W1: the archive index, the mirror, the unattended runner, QC, cadence, ingest.

NOTHING HERE TOUCHES THE NETWORK.  The index tests run against a committed
excerpt of the real listing; the download tests drive a fake session.  A test
suite that needs the archive to be up is not a test suite.

The tests that matter most are the boring ones: that an interrupted run leaves
a resumable state and finishes correctly when re-run.  W1 mirrors 76 GB over a
public host and must survive a disconnect, so "resumes correctly" is the
property, not "downloads fast".
"""

from __future__ import annotations

import datetime as dt
import json
import os
import signal
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from stereo_butterflai import grid, reduce as _reduce
from stereo_butterflai.config import load_config
from stereo_butterflai.harvest import cadence, index, ingest, mirror, qc, runner
from stereo_butterflai.io import fits_map, naming

FIXTURES = Path(__file__).parent / "fixtures"
EXCERPT = FIXTURES / "archive_index_excerpt.html"


@pytest.fixture(scope="module")
def excerpt() -> str:
    return EXCERPT.read_text()


# ---------------------------------------------------------------- the index

def test_parses_the_real_listing_layout(excerpt):
    df = index.parse_index(excerpt, root="https://example.invalid/304fits/")
    assert len(df) == 8
    assert list(df.columns) == ["name", "url", "t_obs", "wavelength",
                                "listed_size", "last_modified"]
    # The parent-directory link and the sort-order links are not frames.
    assert df["name"].str.endswith(".fts").all()
    assert (df["wavelength"] == 304).all()
    assert df["t_obs"].is_monotonic_increasing


def test_the_time_comes_from_the_filename_and_nowhere_else(excerpt):
    """Defect D2: there is no DATE-OBS, so the filename IS the timestamp."""
    df = index.parse_index(excerpt)
    row = df[df["name"] == "20120601_000615_304.fts"].iloc[0]
    assert row["t_obs"] == pd.Timestamp("2012-06-01T00:06:15", tz="UTC")
    # ... and the archive's own Last-Modified is a REPROCESSING date, not it.
    assert row["last_modified"].startswith("2016-")


def test_listing_sizes_are_rounded_so_they_are_never_the_integrity_check(excerpt):
    df = index.parse_index(excerpt)
    assert set(df["listed_size"]) == {"25M"}        # Apache rounds; we do not
    assert mirror.expected_bytes() == 25945920      # exact, and checked per file


def test_an_empty_parse_raises_rather_than_reporting_an_empty_archive():
    # A layout change must not read as "the mirror is already complete".
    with pytest.raises(ValueError, match="page layout"):
        index.parse_index("<html><body>nothing here</body></html>")


def test_the_excerpt_carries_the_2014_discontinuity(excerpt):
    """Defect D13: the FITS stop 2014-08-18 and resume 2015-11-03."""
    df = index.parse_index(excerpt)
    d = df["t_obs"].dt.date
    assert dt.date(2014, 8, 18) in set(d)
    assert dt.date(2015, 11, 3) in set(d)
    assert not [x for x in d if dt.date(2014, 8, 19) <= x <= dt.date(2015, 11, 2)]


def test_science_era_ends_at_the_last_fits_frame():
    assert load_config().era["science"].end == dt.date(2014, 8, 18)


def test_era_assignment_labels_the_gaps_honestly(excerpt):
    df = index.parse_index(excerpt)
    era = index.assign_era(df["t_obs"])
    by = dict(zip(df["name"], era))
    assert by["20120601_000615_304.fts"] == "science"
    assert by["20140818_120615_304.fts"] == "science"      # the last one
    assert by["20151103_000505_304.fts"] == "two_observer"
    # 2010-05 predates every named era, and says so rather than guessing.
    assert by["20100513_001615_304.fts"] == "unassigned"


def test_select_window_is_inclusive(excerpt):
    df = index.parse_index(excerpt)
    sel = index.select_window(df, dt.date(2014, 8, 18), dt.date(2014, 8, 18))
    assert len(sel) == 2                                   # both half-day slots


def test_snapshot_round_trips(tmp_path, excerpt):
    df = index.parse_index(excerpt)
    paths = index.snapshot_index(tmp_path, excerpt, df)
    assert paths["html"].exists() and paths["parquet"].exists()
    back = index.load_index(tmp_path)
    pd.testing.assert_frame_equal(df, back)


# --------------------------------------------------------------- the mirror

class FakeResponse:
    def __init__(self, payload: bytes, status: int = 200, start: int = 0,
                 cut: int | None = None):
        self.content = payload
        self.status_code = status
        self._cut = cut
        self.headers = {"Content-Length": str(len(payload) - start)}

    def raise_for_status(self):
        if self.status_code >= 400:
            raise OSError(f"HTTP {self.status_code}")

    def iter_content(self, chunk_size=1 << 20):
        data = self.content if self._cut is None else self.content[:self._cut]
        for i in range(0, len(data), chunk_size):
            yield data[i:i + chunk_size]
        if self._cut is not None:
            raise ConnectionError("connection reset mid-transfer")


class FakeSession:
    """A server that can be told to truncate, fail, or ignore Range."""

    def __init__(self, payload: bytes, *, fail_times: int = 0,
                 truncate_at: int | None = None, ignore_range: bool = False):
        self.payload = payload
        self.fail_times = fail_times
        self.truncate_at = truncate_at
        self.ignore_range = ignore_range
        self.calls: list[dict] = []

    def get(self, url, headers=None, stream=False, timeout=None):
        headers = headers or {}
        self.calls.append(dict(headers))
        if self.fail_times > 0:
            self.fail_times -= 1
            raise ConnectionError("refused")
        start = 0
        rng = headers.get("Range")
        if rng and not self.ignore_range:
            start = int(rng.split("=")[1].split("-")[0])
            resp = FakeResponse(self.payload[start:], status=206,
                                cut=self.truncate_at)
            resp.headers["Content-Length"] = str(len(self.payload) - start)
            return resp
        return FakeResponse(self.payload, status=200, cut=self.truncate_at)


@pytest.fixture
def payload() -> bytes:
    """Exactly one archive file's worth of bytes -- the size IS the check."""
    n = mirror.expected_bytes()
    return (os.urandom(1 << 16) * (n // (1 << 16) + 1))[:n]


def test_a_good_download_lands_atomically(tmp_path, payload):
    sess = FakeSession(payload)
    dest = tmp_path / "20120601_000615_304.fts"
    res = mirror.fetch_one("https://example.invalid/f.fts", dest, session=sess)
    assert res.ok and res.bytes == mirror.expected_bytes()
    assert dest.read_bytes() == payload
    assert not list(tmp_path.glob("*.part"))


def test_a_truncated_download_never_appears_under_its_real_name(tmp_path, payload):
    """The completion test is 'exists at full size', so this must hold."""
    sess = FakeSession(payload, truncate_at=len(payload) // 3)
    dest = tmp_path / "f.fts"
    res = mirror.fetch_one("https://example.invalid/f.fts", dest, session=sess,
                           retries=2, backoff=[0, 0])
    assert not res.ok
    assert not dest.exists()
    assert (tmp_path / "f.fts.part").exists()       # a resume point, not garbage


def test_a_part_file_is_resumed_not_refetched(tmp_path, payload):
    dest = tmp_path / "f.fts"
    part = tmp_path / "f.fts.part"
    part.write_bytes(payload[: len(payload) // 2])
    sess = FakeSession(payload)
    res = mirror.fetch_one("https://example.invalid/f.fts", dest, session=sess)
    assert res.ok and res.resumed
    assert dest.read_bytes() == payload
    assert sess.calls[0]["Range"] == f"bytes={len(payload) // 2}-"


def test_a_server_that_ignores_range_restarts_cleanly(tmp_path, payload):
    dest = tmp_path / "f.fts"
    (tmp_path / "f.fts.part").write_bytes(payload[:1000])
    sess = FakeSession(payload, ignore_range=True)
    res = mirror.fetch_one("https://example.invalid/f.fts", dest, session=sess)
    assert res.ok and dest.read_bytes() == payload      # not 1000 bytes too long


def test_transient_failures_are_retried_then_reported(tmp_path, payload):
    sess = FakeSession(payload, fail_times=2)
    dest = tmp_path / "f.fts"
    res = mirror.fetch_one("https://example.invalid/f.fts", dest, session=sess,
                           retries=3, backoff=[0, 0, 0])
    assert res.ok and res.attempts == 3

    sess = FakeSession(payload, fail_times=99)
    res = mirror.fetch_one("https://example.invalid/f.fts", tmp_path / "g.fts",
                           session=sess, retries=2, backoff=[0, 0])
    assert not res.ok and "ConnectionError" in res.error


def test_a_complete_file_is_skipped_not_refetched(tmp_path, payload):
    dest = tmp_path / "f.fts"
    dest.write_bytes(payload)
    sess = FakeSession(payload)
    res = mirror.fetch_one("https://example.invalid/f.fts", dest, session=sess)
    assert res.ok and res.skipped and sess.calls == []


def test_mirror_is_idempotent_and_resumes(tmp_path, payload):
    rows = [{"name": f"{i:08d}_000615_304.fts", "url": f"https://example.invalid/{i}"}
            for i in range(5)]
    factory = lambda: FakeSession(payload)          # noqa: E731
    first = mirror.mirror(rows[:2], tmp_path, connections=2, session_factory=factory)
    assert all(r.ok for r in first)
    second = mirror.mirror(rows, tmp_path, connections=2, session_factory=factory)
    assert sum(r.skipped for r in second) == 2      # the two already there
    assert sum(r.ok and not r.skipped for r in second) == 3
    assert len(list(tmp_path.glob("*.fts"))) == 5


# ------------------------------------------------- the unattended machinery

def test_the_lock_refuses_a_second_run(tmp_path, monkeypatch):
    monkeypatch.setenv("STEREO_BFLY_DATA", str(tmp_path))
    load_config(reload=True)
    try:
        with runner.Runner("probe", total=1):
            with pytest.raises(RuntimeError, match="already holds"):
                with runner.Runner("probe", total=1):
                    pass
    finally:
        monkeypatch.delenv("STEREO_BFLY_DATA", raising=False)
        load_config(reload=True)


def test_state_is_always_valid_json_while_running(tmp_path):
    state = tmp_path / "s.json"
    with runner.Runner("probe", total=3, state_path=state) as run:
        for _ in range(3):
            run.progress(done=1, nbytes=10)
            run.flush(force=True)
            assert json.loads(state.read_text())["stage"] == "probe"
    final = json.loads(state.read_text())
    assert final["status"] == "complete" and final["done"] == 3 and final["remaining"] == 0


def test_a_signal_sets_the_stop_flag_instead_of_killing_the_run(tmp_path):
    state = tmp_path / "s.json"
    with runner.Runner("probe", total=10, state_path=state) as run:
        assert not run.stopping
        os.kill(os.getpid(), signal.SIGTERM)        # handler installed by Runner
        assert run.stopping                         # flag set, process alive
        run.progress(done=1)
    assert json.loads(state.read_text())["status"] == "interrupted"


def test_a_killed_run_resumes_and_redoes_nothing(tmp_path):
    """The property that actually matters when a 2 h job is interrupted."""
    ledger = tmp_path / "ledger.jsonl"
    for i in range(2):
        ingest.append_ledger(ledger, {"ok": True, "path": f"f{i}.fts",
                                      "frame_index": i, "t_obs": f"2012-06-0{i+1}"})
    done = ingest.read_ledger(ledger)
    assert set(done) == {"f0.fts", "f1.fts"}

    tasks = [{"path": str(tmp_path / f"f{i}.fts"), "frame_index": i} for i in range(5)]
    todo = [t for t in tasks if Path(t["path"]).name not in done]
    assert [t["frame_index"] for t in todo] == [2, 3, 4]


def test_a_torn_final_ledger_line_is_ignored(tmp_path):
    ledger = tmp_path / "ledger.jsonl"
    ingest.append_ledger(ledger, {"ok": True, "path": "f0.fts", "frame_index": 0})
    with open(ledger, "a") as fh:
        fh.write('{"ok": true, "path": "f1.fts", "frame_in')   # power cut
    done = ingest.read_ledger(ledger)
    assert set(done) == {"f0.fts"}          # f1 is simply redone


def test_detach_leaves_a_process_that_outlives_its_parent(tmp_path):
    """The whole point: the child must not die with the shell that started it."""
    script = tmp_path / "child.py"
    script.write_text(
        "import os, sys, time\n"
        f"open({str(tmp_path / 'ppid.txt')!r}, 'w').write(str(os.getppid()))\n"
        "time.sleep(30)\n"
    )
    proc = subprocess.Popen(
        [sys.executable, str(script)], start_new_session=True,
        stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL)
    try:
        # Its session id is its own pid: it leads a new session, so it is not in
        # the starting shell's process group and no SIGHUP reaches it.
        sid = int(subprocess.run(["ps", "-o", "sid=", "-p", str(proc.pid)],
                                 capture_output=True, text=True).stdout.strip())
        assert sid == proc.pid
    finally:
        proc.kill()
        proc.wait()


# -------------------------------------------------------------------- QC

def _header(date="2016-01-26"):
    return {"DATE": date, "CTYPE1": "CRLN-CEA", "CTYPE2": "CRLT-CEA",
            "CDELT2": 0.1, "NAXIS2": 1801}


def _stats(**kw):
    base = {"nan_frac": 0.0001, "nan_frac_working": 0.0001, "lon_gap_frac": 0.0,
            "quiet_sun": 390.0, "quiet_sun_native": 388.0, "p99": 1500.0,
            "coverage_frac": 1.0,
            "native_shape": [grid.NATIVE_NLAT, grid.NATIVE_NLON]}
    base.update(kw)
    return base


def test_qc_flags_are_drawn_only_from_the_vocabulary():
    t = dt.datetime(2012, 6, 1, 0, 6, 15, tzinfo=dt.timezone.utc)
    flags = qc.qc_flags(t_obs=t, header=_header(), stats=_stats(), era="science",
                        local_bytes=mirror.expected_bytes())
    assert set(flags) <= set(naming.QC_FLAGS)
    assert flags == ["post_reprocessing"]           # D3, and only D3


def test_off_hour_fires_on_the_real_off_hour_frame():
    t = dt.datetime(2014, 6, 21, 12, 36, 15, tzinfo=dt.timezone.utc)
    flags = qc.qc_flags(t_obs=t, header=_header(), stats=_stats(), era="science",
                        local_bytes=mirror.expected_bytes())
    assert "off_hour" in flags
    on_slot = dt.datetime(2014, 6, 21, 12, 6, 15, tzinfo=dt.timezone.utc)
    assert "off_hour" not in qc.qc_flags(
        t_obs=on_slot, header=_header(), stats=_stats(), era="science",
        local_bytes=mirror.expected_bytes())


def test_a_truncated_file_earns_the_one_flag_w1_added():
    t = dt.datetime(2012, 6, 1, 0, 6, 15, tzinfo=dt.timezone.utc)
    flags = qc.qc_flags(t_obs=t, header=_header(), stats=_stats(), era="science",
                        local_bytes=123)
    assert "byte_count_mismatch" in flags


def test_partial_coverage_fires_against_the_era_expectation():
    t = dt.datetime(2012, 6, 1, 0, 6, 15, tzinfo=dt.timezone.utc)
    kw = dict(header=_header(), local_bytes=mirror.expected_bytes())
    assert "partial_coverage" in qc.qc_flags(
        t_obs=t, stats=_stats(lon_gap_frac=0.12), era="science", **kw)
    # the ramp-in era is ALLOWED an 8% gap, so the same number is not a defect there
    assert "partial_coverage" not in qc.qc_flags(
        t_obs=dt.datetime(2010, 9, 1, tzinfo=dt.timezone.utc),
        stats=_stats(lon_gap_frac=0.07), era="ramp_in", **kw)


def test_shape_mismatch_fires_on_a_non_native_frame():
    t = dt.datetime(2012, 6, 1, 0, 6, 15, tzinfo=dt.timezone.utc)
    flags = qc.qc_flags(t_obs=t, header=_header(), stats=_stats(native_shape=[100, 100]),
                        era="science", local_bytes=mirror.expected_bytes())
    assert "shape_mismatch" in flags


# -------------------------------------------------------------- the cadence

def test_slot_grid_is_the_nominal_twelve_hour_grid():
    s = cadence.slot_grid(dt.date(2012, 6, 1), dt.date(2012, 6, 2))
    assert len(s) == 4
    assert [t.hour for t in s] == [0, 12, 0, 12]


def test_frames_match_their_nearest_slot_despite_the_compositing_minute():
    frames = pd.DataFrame({
        "name": ["a.fts", "b.fts"],
        "t_obs": pd.to_datetime(["2012-06-01T00:06:15", "2012-06-01T12:16:15"], utc=True),
    })
    s = cadence.match_slots(frames, dt.date(2012, 6, 1), dt.date(2012, 6, 1))
    assert s["present"].tolist() == [True, True]
    assert s["offset_min"].tolist() == [6.25, 16.25]


def test_a_missing_day_shows_up_as_a_gap_run():
    frames = pd.DataFrame({
        "name": ["a.fts", "b.fts"],
        "t_obs": pd.to_datetime(["2012-06-01T00:06:15", "2012-06-05T00:06:15"], utc=True),
    })
    s = cadence.match_slots(frames, dt.date(2012, 6, 1), dt.date(2012, 6, 5))
    assert int(s["present"].sum()) == 2
    gaps = cadence.gap_runs(s)
    assert len(gaps) == 1 and gaps.iloc[0]["n_slots"] == 7


# -------------------------------------------------------- coverage and ingest

def test_coverage_counts_agree_with_the_reduction_exactly():
    """A working cell is NaN exactly where no native pixel in it was finite."""
    rng = np.random.default_rng(0)
    native = rng.normal(390, 30, (grid.NATIVE_NLAT, grid.NATIVE_NLON)).astype("float32")
    native[100:140, 200:260] = np.nan              # a no-coverage patch
    native[500, 1000] = np.nan                     # a single dead pixel
    working = _reduce.to_working(native)
    cov = _reduce.coverage_count(native)
    assert cov.dtype == np.uint8 and cov.shape == working.shape
    assert np.array_equal(np.isnan(working), cov == 0)
    assert cov.max() == grid.BLOCK ** 2
    # native rows 100:140, cols 200:260  ->  working rows 25:35, cols 50:65
    assert cov[30, 55] == 0                        # inside the patch
    # native (500, 1000) -> working (125, 250), one of sixteen pixels gone
    assert cov[125, 250] == grid.BLOCK ** 2 - 1


def test_coverage_is_full_on_the_committed_real_frames(real_frames):
    z, _ = real_frames
    data = z["data"]
    assert np.isfinite(data).mean() > 0.99         # the science window has no gap


@pytest.mark.parametrize("n", [2])
def test_ingest_end_to_end_writes_cube_rows_in_timestamp_order(tmp_path, n):
    """The real code path: FITS -> QC -> reduce -> chunk -> manifest."""
    from astropy.io import fits
    from stereo_butterflai.io import store, tables

    raw = tmp_path / "raw"
    raw.mkdir()
    names, times = [], []
    rng = np.random.default_rng(1)
    for i in range(n):
        arr = rng.normal(390 - 40 * i, 20,
                         (grid.NATIVE_NLAT, grid.NATIVE_NLON)).astype("float32")
        arr[:, 10:20] = np.nan                     # a longitude gap to count
        name = f"2012060{i + 1}_000615_304.fts"
        hdu = fits.PrimaryHDU(arr)
        hdu.header["DATE"] = "2016-01-26"          # D3, as the real files carry
        hdu.header["CTYPE1"] = "CRLN-CEA"
        hdu.header["CTYPE2"] = "CRLT-CEA"
        hdu.header["CDELT2"] = 0.1
        hdu.writeto(raw / name)
        names.append(name)
        times.append(f"2012-06-0{i + 1}T00:06:15+00:00")

    frames = pd.DataFrame({
        "name": names,
        "url": [f"https://example.invalid/{x}" for x in names],
        "t_obs": pd.to_datetime(times, utc=True),
        "wavelength": 304,
        "last_modified": "2016-01-27 10:16",
    })
    cube = tmp_path / "c.zarr"
    store.create_cube(cube, pd.to_datetime(frames["t_obs"]).dt.tz_localize(None).to_numpy())
    tasks = ingest.build_tasks(frames, raw, cube)
    ledger = tmp_path / "ledger.jsonl"
    counts = ingest.ingest(tasks, ledger, workers=2)
    assert counts["done"] == n and counts["failed"] == 0

    man = ingest.assemble_manifest(ledger)
    assert len(man) == n
    assert list(man["frame_index"]) == list(range(n))
    assert man["t_obs"].is_monotonic_increasing
    for col in naming.FRAME_MANIFEST_COLUMNS:
        assert col in man.columns, col
    # The quiet-Sun reference is the WORKING-grid median, and it drifts with the
    # injected gain -- which is the whole reason thresholds are relative (D4/H2).
    assert man["quiet_sun"].iloc[0] > man["quiet_sun"].iloc[-1]
    assert (man["lon_gap_frac"] > 0).all()         # the injected gap is seen
    assert all("post_reprocessing" in f for f in man["qc_flags"])

    ds = store.open_cube(cube)
    assert ds.sizes == {"time": n, "lat": grid.WORKING_NLAT, "lon": grid.WORKING_NLON}
    assert "coverage" in ds
    first = ds["euv304"].isel(time=0).values
    # native cols 10:20 are NaN, so working cols 3 and 4 (native 12:19) are
    # fully uncovered while col 2 (native 8:11) keeps two live pixels -- which
    # is the NaN-aware block mean behaving as documented.
    assert np.isnan(first[:, 3:5]).all()
    assert np.isfinite(first[:, 2]).all()
    assert int(ds["coverage"].isel(time=0).max()) == grid.BLOCK ** 2

    # Re-running must do nothing at all.
    again = ingest.ingest(tasks, ledger, workers=2)
    assert again["done"] == 0 and again["skipped"] == n

    tables.write_table(man, tmp_path / "frames.parquet",
                       required=naming.FRAME_MANIFEST_COLUMNS)


def test_a_cube_of_the_wrong_length_is_refused_not_appended_to(tmp_path):
    """frame_index is a POSITION; ingesting into a differently sized cube would
    shift every frame against its timestamp without failing."""
    import numpy as np
    from stereo_butterflai.io import store

    cube = tmp_path / "c.zarr"
    times = np.array(["2012-06-01T00:06:15", "2012-06-01T12:06:15"],
                     dtype="datetime64[ns]")
    store.create_cube(cube, times)
    assert ingest.cube_mismatch(cube, 2) is None
    why = ingest.cube_mismatch(cube, 3)
    assert why and "misalign every frame_index" in why
    assert ingest.cube_mismatch(tmp_path / "absent.zarr", 99) is None


# ---------------------------------------------------------------------------
# D15 -- a missing observer written as near-zero noise rather than NaN.
#
# This is the defect that no existing guard caught: the wedge is finite, so
# nan_fraction, longitude_gap_fraction and coverage_count all read it as good
# data, while its near-zero values drag the quiet-Sun median -- and therefore
# every pre-registered threshold -- down by up to 25%.
# ---------------------------------------------------------------------------

def _frame_with_wedge(lo: int, hi: int, *, value: float = -0.4,
                      quiet: float = 400.0) -> np.ndarray:
    """A working-grid frame that is quiet everywhere but a longitude wedge."""
    a = np.full((grid.WORKING_NLAT, grid.WORKING_NLON), quiet, dtype=np.float32)
    cols = np.arange(grid.WORKING_NLON)
    sel = ((cols >= lo) & (cols < hi)) if lo < hi else ((cols >= lo) | (cols < hi))
    a[:, sel] = value
    return a


def test_a_near_zero_wedge_is_not_counted_as_data():
    a = _frame_with_wedge(100, 400)
    # the whole point: it is finite, so the NaN-based guards see nothing
    assert np.isfinite(a).all()
    assert fits_map.nan_fraction(a) == 0.0
    # but the quiet-Sun reference must be the quiet Sun, not a blend
    assert fits_map.quiet_sun_level(a) == pytest.approx(400.0)
    assert fits_map.longitude_gap_fraction(a) == pytest.approx(300 / 900)


def test_a_wedge_of_plain_zeros_is_caught_too():
    # the compositor wrote negatives in the two real cases, but zero is the
    # value a reader would expect, and it must not be data either
    a = _frame_with_wedge(0, 200, value=0.0)
    assert fits_map.quiet_sun_level(a) == pytest.approx(400.0)
    assert fits_map.low_signal_fraction(a) == pytest.approx(200 / 900)


def test_low_signal_fraction_and_wedge_are_zero_on_a_clean_frame():
    a = np.full((grid.WORKING_NLAT, grid.WORKING_NLON), 400.0, dtype=np.float32)
    assert fits_map.low_signal_fraction(a) == 0.0
    assert fits_map.low_signal_wedge_deg(a) == 0.0


def test_the_wedge_width_is_measured_across_the_longitude_seam():
    """D12: the seam is not an edge.  A wedge straddling lon=0 is ONE wedge."""
    a = _frame_with_wedge(850, 50)          # 50 columns past the seam, 50 before
    assert fits_map.low_signal_wedge_deg(a) == pytest.approx(100 * grid.WORKING_D)


def test_a_wedge_earns_the_low_signal_flag_and_a_speck_does_not():
    cfg = load_config()
    clean = np.full((grid.WORKING_NLAT, grid.WORKING_NLON), 400.0, dtype=np.float32)
    speck = clean.copy()
    speck[223:227, 10:14] = -30.0           # a few bad pixels near the equator
    wedge = _frame_with_wedge(300, 600)

    for arr, want in ((clean, False), (speck, False), (wedge, True)):
        stats = {"low_signal_wedge_deg": fits_map.low_signal_wedge_deg(arr),
                 "lon_gap_frac": fits_map.longitude_gap_fraction(arr),
                 "native_shape": [grid.NATIVE_NLAT, grid.NATIVE_NLON]}
        flags = qc.qc_flags(
            t_obs=dt.datetime(2012, 6, 1, 0, 6, 15, tzinfo=dt.timezone.utc),
            header={"DATE": "2016-01-26"}, stats=stats, era="science",
            local_bytes=int(cfg.harvest["expected_bytes"]))
        assert ("low_signal_wedge" in flags) is want

    # the speck is still visible as a covariate, which is the point of keeping
    # the fraction as a number rather than only a flag
    assert fits_map.low_signal_fraction(speck) > 0
    assert fits_map.low_signal_wedge_deg(speck) == 0.0


def test_the_floor_must_stay_below_any_real_quiet_sun():
    """The config guard, so a future edit cannot quietly eat real data."""
    cfg = load_config()
    assert 0.0 < cfg.preregistered.low_signal_floor < 20.0


def test_a_ledger_row_from_a_different_config_is_not_a_completed_frame(tmp_path):
    """Resumption must mean "this work is done", not "a file of this name was".

    Found the hard way: after the D15 fix changed what `quiet_sun` means, a
    surviving ledger let the pipeline skip all 2928 frames and assemble a
    manifest out of statistics computed under the previous config.  Nothing
    raised; the numbers were simply the old ones.
    """
    led = tmp_path / "ledger.jsonl"
    ingest.append_ledger(led, {"ok": True, "path": "a.fts", "config_hash": "OLD",
                               "frame_index": 0})
    ingest.append_ledger(led, {"ok": True, "path": "b.fts", "config_hash": "NEW",
                               "frame_index": 1})

    assert set(ingest.read_ledger(led)) == {"a.fts", "b.fts"}      # no filter
    assert set(ingest.read_ledger(led, "NEW")) == {"b.fts"}
    assert set(ingest.read_ledger(led, "OLD")) == {"a.fts"}
    # a hash that matches nothing means everything is re-done, not nothing
    assert ingest.read_ledger(led, "OTHER") == {}
