"""The cube store: Zarr working format and the HDF5 release export."""

from __future__ import annotations

import numpy as np
import pytest

from stereo_butterflai import grid
from stereo_butterflai.config import load_config
from stereo_butterflai.io import store


@pytest.fixture
def small_cube(tmp_path, real_frames):
    """A 3-frame cube built from the real fixture frames, upsampled to working."""
    z, meta = real_frames
    times = np.array([e["t_obs"][:19] for e in meta["frames"]], dtype="datetime64[ns]")
    path = tmp_path / "cube.zarr"
    store.create_cube(path, times)
    # Nearest-neighbour the 1 deg fixture onto the 0.4 deg working grid.  The
    # ratio is 2.5, not an integer, so this is an index map, not a kron.  Only
    # realistic VALUES matter here; the store does not care how they were made.
    ri = (np.arange(grid.WORKING_NLAT) * z["data"].shape[1]) // grid.WORKING_NLAT
    ci = (np.arange(grid.WORKING_NLON) * z["data"].shape[2]) // grid.WORKING_NLON
    frames = []
    for i in range(3):
        f = z["data"][i][np.ix_(ri, ci)].astype("f4")
        f[:, :3] = np.nan
        frames.append(f)
        store.write_frame(path, i, f)
    return path, np.stack(frames)


def test_cube_geometry_and_attrs(small_cube):
    path, _ = small_cube
    ds = store.open_cube(path)
    assert dict(ds.sizes) == {"time": 3, "lat": 450, "lon": 900}
    np.testing.assert_allclose(ds["lat"].values, grid.working_lat())
    np.testing.assert_allclose(ds["lon"].values, grid.working_lon())
    assert ds.attrs["grid_version"] == grid.GRID_VERSION
    assert ds.attrs["config_hash"]
    assert "wrong on both axes" in ds.attrs["wcs_note"]


def test_one_chunk_per_frame(small_cube):
    """What makes W1's harvest safely parallel across workers."""
    import zarr
    path, _ = small_cube
    root = zarr.open_group(str(path), mode="r")
    assert tuple(root["euv304"].chunks) == tuple(load_config().storage["chunk"])


def test_valid_mask_is_derived_from_nan(small_cube):
    path, frames = small_cube
    ds = store.open_cube(path)
    np.testing.assert_array_equal(ds["valid"].values, ~np.isnan(frames))


def test_hdf5_roundtrip_is_bitwise(small_cube, tmp_path):
    """The release format must not quietly change a single bit."""
    path, _ = small_cube
    src = store.open_cube(path).load()
    store.to_hdf5(path, tmp_path / "cube.h5")
    back = store.from_hdf5(tmp_path / "cube.h5")

    for var in ("euv304", "valid", "coverage"):
        a, b = src[var].values, back[var].values
        assert a.dtype == b.dtype
        np.testing.assert_array_equal(np.nan_to_num(a, nan=-9e9),
                                      np.nan_to_num(b, nan=-9e9))
        np.testing.assert_array_equal(np.isnan(a), np.isnan(b))
    for c in ("time", "lat", "lon"):
        np.testing.assert_array_equal(src[c].values, back[c].values)
    assert src.attrs["config_hash"] == back.attrs["config_hash"]
    assert src.attrs["grid_version"] == back.attrs["grid_version"]


def test_write_frame_rejects_a_wrong_shape(small_cube):
    path, _ = small_cube
    with pytest.raises(ValueError, match="frame shape"):
        store.write_frame(path, 0, np.zeros((100, 100), dtype="f4"))


def test_write_frame_rejects_a_mismatched_coverage_array(small_cube):
    path, frames = small_cube
    with pytest.raises(ValueError, match="coverage shape"):
        store.write_frame(path, 0, frames[0],
                          coverage=np.zeros((10, 10), dtype="uint8"))


def test_coverage_defaults_to_full_where_the_frame_is_finite(small_cube):
    """Omitted coverage degrades gracefully; W1 always passes the real counts."""
    path, frames = small_cube
    ds = store.open_cube(path)
    cov = ds["coverage"].values
    assert cov.dtype == np.uint8
    assert cov.max() == grid.BLOCK ** 2
    np.testing.assert_array_equal(cov == 0, np.isnan(frames))


def test_coverage_is_stored_as_written(small_cube):
    """A partially covered cell must keep its count, not be rounded to 0 or 16."""
    path, frames = small_cube
    cov = np.full(frames[0].shape, grid.BLOCK ** 2, dtype="uint8")
    cov[:, :3] = 0                      # the NaN columns the fixture injects
    cov[10, 10] = 7                     # a seam cell: 7 of 16 native pixels
    store.write_frame(path, 0, frames[0], coverage=cov)
    ds = store.open_cube(path)
    assert int(ds["coverage"].isel(time=0)[10, 10]) == 7
