"""W4 stage 4: the KMAS near-side benchmark.

The tests that earn their place here are the ones guarding a conclusion, not
the ones re-stating the code: that the benchmark is immune to KMAS defect D6,
that containment never degrades into proximity, and that nothing in the
catalogue-writing path can read KMAS at all.
"""

from __future__ import annotations

import ast
import pathlib

import numpy as np
import pandas as pd
import pytest

from stereo_butterflai import grid
from stereo_butterflai.crosslink import benchmark, kmas_reference as kr

ROOT = pathlib.Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests" / "fixtures" / "kmas_2012.csv"


# ------------------------------------------------------------- grid indexing

def test_cell_centres_map_to_their_own_index():
    """The off-by-half-a-cell bug, made impossible rather than avoided."""
    assert (grid.lon_index(grid.working_lon())
            == np.arange(grid.WORKING_NLON)).all()
    assert (grid.lat_index(grid.working_lat())
            == np.arange(grid.WORKING_NLAT)).all()


def test_longitude_index_wraps_and_latitude_index_does_not():
    assert grid.lon_index(-0.1) == grid.lon_index(359.9) == 899
    assert grid.lon_index(360.0) == grid.lon_index(0.0) == 0
    assert grid.lat_index(-95.0) == 0
    assert grid.lat_index(95.0) == grid.WORKING_NLAT - 1


# ----------------------------------------------------------- the match rule

def test_containment_is_membership_and_never_proximity():
    """OUTLINE section 6(a) rejected "centroids are close"; a nearest-object
    fallback would quietly reinstate it."""
    labels = np.zeros((grid.WORKING_NLAT, grid.WORKING_NLON), dtype=np.int32)
    labels[grid.lat_index(0.0), grid.lon_index(40.0)] = 7

    inside, lab = benchmark.recover(labels, np.array([40.0]), np.array([0.0]))
    assert inside.all() and lab[0] == 7

    # One cell away is a miss, however close it looks.
    outside, lab = benchmark.recover(labels, np.array([40.8]), np.array([0.0]))
    assert not outside.any() and lab[0] == 0


def test_a_group_is_assigned_to_one_frame_only():
    """At a 12 h cadence a +/-12 h window catches two frames.  Counting the
    group twice would weight it double for no reason but cadence."""
    frames = pd.DataFrame({"t_obs": pd.to_datetime(
        ["2012-01-01T00:00Z", "2012-01-01T12:00Z", "2012-01-02T00:00Z"])})
    kmas = pd.DataFrame({"t_obs": pd.to_datetime(["2012-01-01T10:00Z"]),
                         "group_id": ["g"], "lon": [10.0], "lat": [5.0]})
    out = benchmark.assign_to_frames(kmas, frames, window_h=12.0)
    assert len(out) == 1
    assert out["frame_row"].iloc[0] == 1          # the 12:00 frame, 2 h away
    assert abs(out["dt_hours"].iloc[0] + 2.0) < 1e-9


def test_a_group_outside_every_window_is_dropped_and_counted():
    """A day we cannot benchmark is a coverage property, not a detection
    failure.  Conflating them understates recall."""
    frames = pd.DataFrame({"t_obs": pd.to_datetime(["2012-01-01T00:00Z"])})
    kmas = pd.DataFrame({"t_obs": pd.to_datetime(
        ["2012-01-01T01:00Z", "2012-03-01T00:00Z"]),
        "group_id": ["a", "b"], "lon": [1.0, 2.0], "lat": [0.0, 0.0]})
    out = benchmark.assign_to_frames(kmas, frames, window_h=12.0)
    assert len(out) == 1
    assert out.attrs["unbenchmarkable_group_days"] == 1


# -------------------------------------------------- KMAS defect D6 / F2

@pytest.mark.skipif(not FIXTURE.exists(), reason="KMAS fixture not built")
def test_recall_is_immune_to_the_reused_group_id_defect():
    """D6 (the sibling repo's F2): ``group_id`` is reused for physically
    distinct groups.  The benchmark keys on (epoch, lon, lat), so scrambling
    every id must leave the recall number bit-for-bit unchanged.  If this
    ever fails, something started keying on the id."""
    df = kr.load(FIXTURE)
    assert len(df) > 0

    labels = np.zeros((grid.WORKING_NLAT, grid.WORKING_NLON), dtype=np.int32)
    labels[200:260, 100:400] = 3           # an arbitrary but fixed footprint

    rec_a, _ = benchmark.recover(labels, df["lon"].to_numpy(),
                                 df["lat"].to_numpy())

    scrambled = df.copy()
    scrambled["group_id"] = "COLLIDED"     # the defect at its worst
    rec_b, _ = benchmark.recover(labels, scrambled["lon"].to_numpy(),
                                 scrambled["lat"].to_numpy())

    assert np.array_equal(rec_a, rec_b)
    assert 0 < rec_a.sum() < len(rec_a)    # the test would be vacuous otherwise


@pytest.mark.skipif(not FIXTURE.exists(), reason="KMAS fixture not built")
def test_the_reader_drops_spotless_days_and_keeps_positions():
    df = kr.load(FIXTURE)
    assert list(df.columns) == list(kr.COLUMNS)
    assert df["lat"].notna().all() and df["lon"].notna().all()
    assert df["lon"].between(0.0, 360.0).all()
    assert df["t_obs"].is_monotonic_increasing


# ------------------------------------------- KMAS selects nothing (D4)

def test_no_catalogue_writing_module_can_read_kmas():
    """Decision D4, enforced structurally rather than promised in prose.

    The primary cell is pre-registered by gate margin.  If a module that
    writes the catalogue could read KMAS, "the benchmark selects nothing"
    would be a claim about intent instead of a property of the code.
    """
    writers = [ROOT / "pipelines" / "detect_frames.py",
               ROOT / "pipelines" / "build_catalogue.py",
               ROOT / "stereo_butterflai" / "catalog" / "schema.py",
               ROOT / "stereo_butterflai" / "detect" / "qc.py",
               ROOT / "stereo_butterflai" / "detect" / "attributes.py",
               ROOT / "stereo_butterflai" / "detect" / "baseline.py"]
    for path in writers:
        if not path.exists():
            continue
        tree = ast.parse(path.read_text())
        names = []
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                names += [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                names.append(node.module or "")
                names += [f"{node.module}.{a.name}" for a in node.names]
        offending = [n for n in names if "kmas" in n.lower()
                     or "crosslink" in n.lower()]
        assert not offending, f"{path.name} imports {offending}"
        # Nor by the back door: reading the CSV straight off the config key
        # would bypass the reader entirely, so the key itself is forbidden
        # here.  Saying in prose that the catalogue does NOT filter on KMAS
        # is fine and expected -- that is documentation, not a read.
        src = path.read_text()
        assert "kmas_csv" not in src, (
            f"{path.name} names the KMAS config key")


def test_recall_summary_carries_the_counts_behind_each_point():
    """A recall of 1.00 from two groups and from four hundred are not the
    same number; a curve showing only the fraction cannot be read safely."""
    df = pd.DataFrame({"mu_to_winner": [0.1, 0.2, 0.9, 0.95],
                       "recovered": [False, True, True, True]})
    out = benchmark.summarise(df, by="mu_to_winner",
                              bins=np.array([0.0, 0.5, 1.0]))
    assert {"n", "n_recovered", "recall", "recall_err"} <= set(out.columns)
    assert out["n"].sum() == 4
    assert out.loc[0, "recall"] == pytest.approx(0.5)
    assert out.loc[1, "recall"] == pytest.approx(1.0)


# ------------------------------------------- recall belongs to ONE detector
def test_the_benchmark_writes_a_separate_table_per_detector():
    """Recall is not a property of the data; it is a property of a detector.

    After the promotion there are two catalogues, and the inviting shortcut
    is to quote the baseline's completeness curve beside the promoted
    catalogue's objects.  The filenames and the resume keys must differ, so
    that running the promoted benchmark cannot overwrite the evidence and
    the two curves cannot be silently conflated.
    """
    import sys
    sys.path.insert(0, str(ROOT / "pipelines"))
    from benchmark_kmas import ledger_path, shard_path     # noqa: PLC0415
    from _w4_common import work_hash_for                   # noqa: PLC0415

    assert ledger_path("parity", "baseline") != ledger_path("parity",
                                                            "adaptive")
    assert shard_path("parity", 7, "baseline") != shard_path("parity", 7,
                                                             "adaptive")
    # the baseline's own paths are UNCHANGED, so its 1260 shards stay
    # addressable under their original names
    assert ledger_path("parity", "baseline").name == ".kmas_parity_done.jsonl"
    assert work_hash_for("baseline") != work_hash_for("adaptive")


def test_the_benchmark_detects_with_the_detector_it_is_told_to():
    """Containment is tested against a label map, so the label map must come
    from the same rule that wrote the catalogue being described.

    Benchmarking the promoted catalogue with the baseline's morphology would
    produce a recall number for a detector nobody is using.
    """
    import sys
    sys.path.insert(0, str(ROOT / "pipelines"))
    import benchmark_kmas                                   # noqa: PLC0415

    rng = np.random.default_rng(4)
    field = rng.normal(1.0, 0.1, size=(450, 900))
    field[200:230, 400:460] = 6.0          # one unmistakable region
    mu = np.full_like(field, 0.9)
    win = np.zeros_like(field, dtype=int)
    groups = pd.DataFrame({"group_id": [1], "lon": [172.0], "lat": [-3.0],
                           "area_corr": [300.0], "dt_hours": [0.0]})

    base = benchmark_kmas.benchmark_one_frame(
        field, mu, win, groups, [(1.9, 15.0)], detector="baseline")
    adap = benchmark_kmas.benchmark_one_frame(
        field, mu, win, groups, [(3.0, 15.0)], detector="adaptive")
    # Both find it -- the point is that they used different thresholds, which
    # shows in the cell each row is labelled with.
    assert bool(base.recovered.iloc[0]) and bool(adap.recovered.iloc[0])
    assert float(base.rung.iloc[0]) == 1.9
    assert float(adap.rung.iloc[0]) == 3.0
