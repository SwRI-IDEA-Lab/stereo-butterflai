"""The test that proves W0 did its job.

Builds the synthetic cube, writes it through the real store, reads it back,
thresholds it at the middle rung of the PRE-REGISTERED ladder with a per-frame
relative threshold, runs WRAP-SAFE connected components, links by best overlap,
and recovers the ground truth.

It exercises grid + reduce + config + store + resources + the fixture in one
pass, without touching a byte of the 70 GB archive.  If this passes, W1 can
start by calling these modules rather than by inventing them.
"""

from __future__ import annotations

import numpy as np
import pytest

from stereo_butterflai import grid, resources
from stereo_butterflai.detect import baseline
from stereo_butterflai.config import load_config
from stereo_butterflai.io import store

BAND = np.abs(grid.working_lat()) <= 60.0


# The detector itself now lives in stereo_butterflai.detect.baseline -- this
# test is where its wrap behaviour was first proved (defect D12), and it must
# keep proving it against the PROMOTED code rather than a private copy.  Two
# copies of "what counts as an object" is two places for object identity to
# drift, in a project whose whole subject is object identity.
_detect = baseline.detect


def test_end_to_end(tmp_path, synthetic):
    frames, truth, _ = synthetic
    cfg = load_config()

    # Shared machine: the suite must never grab the box.
    assert resources.worker_count() <= cfg.resources.max_workers

    # --- round-trip through the real store -------------------------------
    times = (np.datetime64("2012-06-01T00:06")
             + np.arange(len(frames)) * np.timedelta64(12, "h"))
    cube = tmp_path / "smoke.zarr"
    store.create_cube(cube, times)
    for i, f in enumerate(frames):
        store.write_frame(cube, i, f)
    ds = store.open_cube(cube).load()
    np.testing.assert_array_equal(np.isnan(ds["euv304"].values), np.isnan(frames))

    thr = cfg.preregistered.threshold_ladder[1]        # 1.9, the middle rung
    min_area = cfg.preregistered.min_area_deg2[1]      # 15 deg^2

    # --- detect ----------------------------------------------------------
    per_frame = []
    for i in range(len(frames)):
        labels, areas = _detect(ds["euv304"].values[i], thr, min_area)
        per_frame.append(labels)
        n_truth = len(truth[truth.frame == i])
        assert labels.max() == n_truth, (
            f"frame {i}: detected {labels.max()} objects, ground truth {n_truth}")

    # --- the seam object is ONE object, in every frame --------------------
    lon = grid.working_lon()
    seam = np.abs(grid.lon_delta(lon, 2.0)) < 10.0
    for i, labels in enumerate(per_frame):
        at_seam = set(np.unique(labels[:, seam])) - {0}
        assert len(at_seam) == 1, f"frame {i}: seam object split into {len(at_seam)}"
        # and it really does wrap: it occupies columns at both ends.
        lab = at_seam.pop()
        cols = np.where((labels == lab).any(axis=0))[0]
        assert cols.min() < 20 and cols.max() > grid.WORKING_NLON - 20

    # --- link by best overlap --------------------------------------------
    ious = []
    for a, b in zip(per_frame[:-1], per_frame[1:]):
        for lab in range(1, a.max() + 1):
            m = a == lab
            best = 0.0
            for lab2 in set(np.unique(b[m])) - {0}:
                m2 = b == lab2
                best = max(best, (m & m2).sum() / (m | m2).sum())
            ious.append(best)

    ious = np.array(ious)
    # Notes measured median best-overlap IoU 0.776 and 93.2% of objects
    # overlapping something in the next frame, at 6 h on the PNGs.
    assert (ious > 0).mean() >= 0.90, f"only {(ious > 0).mean():.1%} linked"
    assert np.median(ious) > 0.5, f"median IoU {np.median(ious):.3f}"


def test_fixed_threshold_would_have_failed_this(synthetic):
    """The SAME pipeline with a stale absolute threshold loses area (hazard H2).

    Both runs use identical morphology, wrap handling and area floor; the only
    difference is whether the threshold tracks the frame's own quiet-Sun level
    or is frozen at frame 0.  By the end of the series the quiet Sun has fallen
    42%, so the frozen threshold is far too high.
    """
    frames, truth, _ = synthetic
    first, last = 0, len(frames) - 1
    stale = 1.9 * np.nanmedian(frames[first][BAND])      # frozen at frame 0

    _, areas_rel = _detect(frames[last], 1.9, 15.0)
    _, areas_fix = _detect(frames[last], 1.9, 15.0, absolute=stale)

    n_truth = len(truth[truth.frame == last])
    assert len(areas_rel) == n_truth, "relative threshold must still find everything"
    assert sum(areas_fix) < 0.6 * sum(areas_rel), (
        f"stale threshold kept {sum(areas_fix):.0f} deg2 of "
        f"{sum(areas_rel):.0f} deg2 -- expected a large loss")
