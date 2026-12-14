"""The synthetic fixture's ground truth: wrap, lineage, coverage, reproducibility."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import ndimage

from stereo_butterflai import grid

BAND = np.abs(grid.working_lat()) <= 60.0


def test_fixture_is_reproducible(synthetic, synthetic_manifest):
    import hashlib
    frames, truth, edges = synthetic
    got = hashlib.sha256(np.nan_to_num(frames, nan=-999.0).tobytes()).hexdigest()
    assert got == synthetic_manifest["frames_sha256"]
    assert len(truth) == synthetic_manifest["n_truth_rows"]
    assert len(edges) == synthetic_manifest["n_lineage_edges"]


def test_seam_object_exists_and_is_recovered_as_one(synthetic):
    frames, truth, _ = synthetic
    assert (truth.gt_id == 1).any()
    f = frames[0]
    mask = np.nan_to_num(f, nan=0.0) > 1.9 * np.nanmedian(f[BAND])

    naive = ndimage.label(mask)[1]
    folded = grid.undouble_labels(ndimage.label(grid.double_longitude(mask))[0], 900)
    # Wrap-aware labelling must find strictly fewer objects than naive, because
    # the seam-straddling object stops being counted twice.
    assert folded.max() == naive - 1


def test_lineage_ground_truth_has_merge_split_birth_and_death(synthetic):
    _, _, edges = synthetic
    kinds = set(edges["kind"])
    assert kinds == {"merge", "split", "birth", "death"}
    # Objects 2 and 3 merge into 23 and split back out.
    assert set(edges[edges.kind == "merge"].id_from) == {2, 3}
    assert set(edges[edges.kind == "split"].id_to) == {2, 3}


def test_object_count_changes_over_the_series_as_designed(synthetic):
    _, truth, _ = synthetic
    ids = {i: sorted(truth[truth.frame == i].gt_id) for i in range(8)}
    assert ids[0] == [1, 2, 3]       # seam object + the two converging
    assert ids[2] == [1, 2, 3, 4]    # object 4 is born
    assert ids[4] == [1, 4, 23]      # 2 and 3 have merged into 23; 4 alive
    assert ids[6] == [1, 2, 3]       # 23 has split back; 4 has died
    assert ids[7] == [1, 2, 3]


def test_no_coverage_wedge_is_present_only_in_frames_three_and_four(synthetic):
    frames, _, _ = synthetic
    lon = grid.working_lon()
    wedge = (lon >= 200.0) & (lon < 230.0)
    for i, f in enumerate(frames):
        frac = np.isnan(f[:, wedge]).mean()
        assert frac == (1.0 if i in (3, 4) else 0.0), i
