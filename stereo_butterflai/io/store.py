"""The cube store: Zarr for working, HDF5 for release.

Working format is Zarr v3 through xarray, chunked ONE FRAME PER CHUNK.  That is
what makes W1's download -> reduce -> write loop safely parallel across the 40
workers the shared-machine budget allows: concurrent writes to independent
chunks are safe in Zarr and are not in HDF5.

Release format is HDF5, exported at W7.  :func:`to_hdf5` / :func:`from_hdf5`
are proven bitwise here in W0 rather than discovered to be a problem at W7.

Format registry for the whole project:
  cubes    -> Zarr (working) + HDF5 (release)
  tables   -> Parquet
  lineage  -> Parquet node table + Parquet edge list, NEVER a pickled graph
              (W7 releases under a DOI; the lineage must be language-neutral)
  manifests-> JSON
"""

from __future__ import annotations

import datetime as dt
from pathlib import Path
from typing import Any, Sequence

import numpy as np
import xarray as xr

from .. import grid
from ..config import config_hash, load_config

__all__ = ["create_cube", "open_cube", "write_frame", "to_hdf5", "from_hdf5",
           "cube_attrs", "create_geometry_cube", "write_geometry_frame",
           "open_geometry_root", "create_conditioned_cube",
           "write_conditioned_frame", "open_conditioned_root",
           "create_label_cube", "write_label_frame", "open_label_root"]

_VAR = "euv304"
_VALID = "valid"
_COVER = "coverage"


def cube_attrs(**extra: Any) -> dict[str, Any]:
    cfg = load_config()
    from ..provenance import git_state
    return {
        "project": cfg.project,
        "grid_version": grid.GRID_VERSION,
        "config_hash": config_hash(cfg.raw),
        "created_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "source_archive": cfg.archive["fits_root"],
        "git_commit": git_state()["commit"] or "",
        "wcs_note": (
            "Coordinates are hard-coded from stereo_butterflai.grid; the source "
            "FITS WCS is wrong on both axes (defect D1) and is never used."
        ),
        **extra,
    }


def _coords(times: Sequence[Any]) -> dict[str, Any]:
    return {
        "time": np.asarray(times, dtype="datetime64[ns]"),
        "lat": grid.working_lat(),
        "lon": grid.working_lon(),
    }


def create_cube(path: str | Path, times: Sequence[Any], *, overwrite: bool = False) -> Path:
    """Create an empty cube sized for ``times``, ready for :func:`write_frame`.

    Frames are written later and independently, which is the whole point of the
    one-chunk-per-frame layout.
    """
    cfg = load_config()
    path = Path(path)
    nt = len(times)
    shape = (nt, grid.WORKING_NLAT, grid.WORKING_NLON)

    ds = xr.Dataset(
        {
            _VAR: (("time", "lat", "lon"), np.full(shape, np.nan, dtype="float32")),
            _VALID: (("time", "lat", "lon"), np.zeros(shape, dtype=bool)),
            _COVER: (("time", "lat", "lon"), np.zeros(shape, dtype="uint8")),
        },
        coords=_coords(times),
        attrs=cube_attrs(),
    )
    ds[_VAR].attrs.update(units="DN/s (relative, cross-instrument; not radiometric)",
                          long_name="304 Angstrom synchronic intensity")
    ds[_VALID].attrs.update(long_name="per-pixel coverage mask (False = no coverage)")
    ds[_COVER].attrs.update(
        long_name="native pixels contributing to this working cell",
        valid_range=[0, grid.BLOCK ** 2],
        note=("The 4x4 block mean is NaN-aware, so a cell on a coverage edge is "
              "the mean of however many native pixels were observed.  This "
              "records how many, which is what weights a partially covered "
              "cell in W3.  coverage == 0 is exactly where euv304 is NaN."),
    )

    chunks = tuple(cfg.storage["chunk"])
    enc = {
        _VAR: {"chunks": chunks},
        _VALID: {"chunks": chunks},
        _COVER: {"chunks": chunks},
    }
    # consolidated=False: consolidated metadata is not part of the Zarr v3
    # spec and warns.  The release format is HDF5 anyway; see to_hdf5.
    ds.to_zarr(path, mode="w" if overwrite else "w-", encoding=enc, consolidated=False)
    return path


def open_cube(path: str | Path, **kw: Any) -> xr.Dataset:
    """Open a cube lazily."""
    return xr.open_zarr(path, consolidated=False, **kw)


def write_frame(path: str | Path, index: int, data: np.ndarray,
                valid: np.ndarray | None = None,
                coverage: np.ndarray | None = None) -> None:
    """Write one frame into an existing cube, in place.

    Safe to call concurrently from different processes for different ``index``
    values: each touches its own chunk.  That is the whole reason the cube is
    chunked one frame at a time, and it is what makes W1's ingest parallel.

    ``coverage`` is :func:`stereo_butterflai.reduce.coverage_count` for this
    frame.  Omitted, it degrades to ``BLOCK**2`` wherever the frame is finite
    and 0 elsewhere -- correct for a fully covered frame and wrong at a seam,
    so W1 always passes it.
    """
    if data.shape != (grid.WORKING_NLAT, grid.WORKING_NLON):
        raise ValueError(
            f"frame shape {data.shape} is not "
            f"({grid.WORKING_NLAT}, {grid.WORKING_NLON})"
        )
    if valid is None:
        valid = ~np.isnan(data)
    if coverage is None:
        coverage = np.where(valid, grid.BLOCK ** 2, 0).astype("uint8")
    if coverage.shape != data.shape:
        raise ValueError(f"coverage shape {coverage.shape} != data shape {data.shape}")

    import zarr
    root = zarr.open_group(str(path), mode="r+")
    root[_VAR][index] = data.astype("float32")
    root[_VALID][index] = valid.astype(bool)
    root[_COVER][index] = coverage.astype("uint8")


def to_hdf5(src: str | Path | xr.Dataset, dest: str | Path) -> Path:
    """Export a cube to the HDF5 release format.

    Coordinates and attributes are preserved; the data are written bitwise.
    Round-tripping through :func:`from_hdf5` must return an identical dataset --
    tests/test_store.py asserts exactly that.
    """
    import h5py

    ds = open_cube(src) if not isinstance(src, xr.Dataset) else src
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)

    with h5py.File(dest, "w") as f:
        for k, v in ds.attrs.items():
            f.attrs[k] = v
        f.create_dataset("time", data=ds["time"].values.astype("int64"))
        f["time"].attrs["units"] = "nanoseconds since 1970-01-01T00:00:00Z"
        f.create_dataset("lat", data=ds["lat"].values)
        f.create_dataset("lon", data=ds["lon"].values)
        for name in (_VAR, _VALID, _COVER):
            d = f.create_dataset(
                name, data=ds[name].values,
                chunks=tuple(load_config().storage["chunk"]),
                compression="gzip", compression_opts=4,
            )
            for k, v in ds[name].attrs.items():
                d.attrs[k] = v
    return dest


def from_hdf5(path: str | Path) -> xr.Dataset:
    """Read back a cube written by :func:`to_hdf5`."""
    import h5py

    with h5py.File(path, "r") as f:
        ds = xr.Dataset(
            {
                _VAR: (("time", "lat", "lon"), f[_VAR][...]),
                _VALID: (("time", "lat", "lon"), f[_VALID][...]),
                _COVER: (("time", "lat", "lon"), f[_COVER][...]),
            },
            coords={
                "time": f["time"][...].astype("datetime64[ns]"),
                "lat": f["lat"][...],
                "lon": f["lon"][...],
            },
            attrs=dict(f.attrs),
        )
        for name in (_VAR, _VALID, _COVER):
            ds[name].attrs.update(dict(f[name].attrs))
    return ds


# ------------------------------------------------------------ W2 geometry

_MU = "mu"
_WINNER = "winner"


def create_geometry_cube(path: str | Path, times: Sequence[Any], *,
                         overwrite: bool = False) -> Path:
    """Create the W2 geometry cube: ``mu`` and ``winner``, one chunk per frame.

    Same grid, same time axis and same chunking as the data cube, so W3 can
    regress intensity on emission angle as a plain aligned-xarray operation
    with no recomputation inside the loop.

    The cube is DERIVED, not primary: ``data/geometry/observers.parquet`` is
    the product of record, and ``geometry.emission.nearest_mu`` reproduces any
    frame from its nine numbers in about a millisecond.  The redundancy is
    paid for in bytes (~5.5 GB on /d0) and guarded by a test that the stored
    copy is bitwise what the function returns, so it cannot drift.
    """
    cfg = load_config()
    path = Path(path)
    nt = len(times)
    shape = (nt, grid.WORKING_NLAT, grid.WORKING_NLON)

    ds = xr.Dataset(
        {
            _MU: (("time", "lat", "lon"), np.full(shape, np.nan, dtype="float32")),
            _WINNER: (("time", "lat", "lon"), np.zeros(shape, dtype="uint8")),
        },
        coords=_coords(times),
        attrs=cube_attrs(
            product="W2 geometry",
            carrington_source=cfg.geometry["carrington_source"],
            ephemeris_source=cfg.geometry["ephemeris_source"],
        ),
    )
    ds[_MU].attrs.update(
        long_name="cos(emission angle) to the best-placed observer",
        note=("Exact at finite distance: mu = (D rho - 1)/sqrt(D^2 + 1 - 2 D rho) "
              "with D the observer distance in solar radii.  NaN where NO observer "
              "sees the pixel -- unobserved and seen-edge-on are different "
              "statements, and conflating them is defect D15 in miniature."),
    )
    ds[_WINNER].attrs.update(
        long_name="which observer is best placed for this pixel",
        flag_values=[0, 1, 2, 3],
        flag_meanings="nobody Earth STEREO-A STEREO-B",
        note=("argmax mu.  The compositor's own rule is winner-takes-all by "
              "apparent distance from disk centre, which is NOT identical near "
              "a seam; see geometry/seams.py, which measures which rule the "
              "data actually follow."),
    )

    chunks = tuple(cfg.storage["chunk"])
    enc = {_MU: {"chunks": chunks}, _WINNER: {"chunks": chunks}}
    ds.to_zarr(path, mode="w" if overwrite else "w-", encoding=enc, consolidated=False)
    return path


def open_geometry_root(path: str | Path):
    """A writable zarr handle to reuse across frames.

    Re-opening the group per frame re-reads its metadata from disk every time.
    Across 2928 frames that dominates the cost of building the cube -- W1
    hid the same cost behind 40 parallel workers; this stage is serial, so it
    opens once.
    """
    import zarr
    return zarr.open_group(str(path), mode="r+")


def write_geometry_frame(path: str | Path, index: int, mu: np.ndarray,
                         winner: np.ndarray, root: Any = None) -> None:
    """Write one geometry frame in place.  Safe to call concurrently.

    Pass ``root`` from :func:`open_geometry_root` to avoid re-opening the
    group for every frame.
    """
    if mu.shape != (grid.WORKING_NLAT, grid.WORKING_NLON):
        raise ValueError(f"mu shape {mu.shape} is not the working grid")
    if winner.shape != mu.shape:
        raise ValueError(f"winner shape {winner.shape} != mu shape {mu.shape}")
    if root is None:
        root = open_geometry_root(path)
    root[_MU][index] = mu.astype("float32")
    root[_WINNER][index] = winner.astype("uint8")


# --------------------------------------------------------- W3 conditioning

_CONTRAST = "contrast"
_EXTRAP = "eps_extrapolated"


def create_conditioned_cube(path: str | Path, times: Sequence[Any], *,
                            eps_model: str = "", eps_hash: str = "",
                            overwrite: bool = False) -> Path:
    """Create the W3 conditioned cube: ``contrast``, ``eps_extrapolated``, ``coverage``.

    Same grid, time axis and chunking as the data and geometry cubes, so W4 can
    detect on it and W9 can weight it as plain aligned-xarray operations.

    ``contrast`` is ``I / (quiet_sun(t) * epsilon(mu, lat))`` -- dimensionless,
    ~1 in the quiet Sun at every emission angle and every epoch.  Because
    epsilon is normalised to 1 at disk centre, THE PRE-REGISTERED LADDER
    APPLIES TO IT VERBATIM; conditioning does not re-register the thresholds
    that were fixed in W0 and hashed ever since.

    Like the geometry cube this is a DERIVED convenience -- the efficiency
    model is the small product of record and
    ``photometry.condition.conditioned_frame`` reproduces any frame from it --
    and a test asserts the stored copy is bitwise what that function returns,
    so the two cannot drift.
    """
    cfg = load_config()
    path = Path(path)
    shape = (len(times), grid.WORKING_NLAT, grid.WORKING_NLON)

    ds = xr.Dataset(
        {
            _CONTRAST: (("time", "lat", "lon"), np.full(shape, np.nan, dtype="float32")),
            _EXTRAP: (("time", "lat", "lon"), np.zeros(shape, dtype=bool)),
            _COVER: (("time", "lat", "lon"), np.zeros(shape, dtype="uint8")),
        },
        coords=_coords(times),
        attrs=cube_attrs(product="W3 conditioned contrast",
                         eps_model=eps_model, eps_section_hash=eps_hash),
    )
    ds[_CONTRAST].attrs.update(
        long_name="quiet-Sun-normalised, limb-corrected 304 Angstrom contrast",
        units="1 (quiet Sun = 1 at every emission angle and epoch)",
        note=("I / (quiet_sun(t) * epsilon(mu, lat)).  quiet_sun removes the "
              "401 -> 346 DN/s secular drift (defect D4 / hazard H2); epsilon "
              "removes the observer-locked limb brightening (hazard H1), which "
              "rotates in the Carrington frame at the Carrington rate and is "
              "therefore the systematic that can imitate an active longitude.  "
              "NaN where no observer sees the pixel or the frame is no-data -- "
              "never 0 (defect D15)."),
    )
    ds[_EXTRAP].attrs.update(
        long_name="epsilon was held flat here rather than fitted",
        note=("True below the CLV fit-domain edge, where preregistered."
              "clv_extrapolation='flat' holds epsilon at its edge value instead "
              "of extrapolating it.  Carried per pixel so W9 can weight or "
              "exclude these rather than W3 having destroyed them: the "
              "worst-viewed longitude sits at mu ~ 0.012 in 2011Q1."),
    )
    ds[_COVER].attrs.update(
        long_name="native pixels contributing to this working cell",
        valid_range=[0, grid.BLOCK ** 2],
        note="Copied from the data cube so this product is self-contained; "
             "verify_w3.py asserts it still matches, so it cannot drift.",
    )

    chunks = tuple(cfg.storage["chunk"])
    enc = {v: {"chunks": chunks} for v in (_CONTRAST, _EXTRAP, _COVER)}
    ds.to_zarr(path, mode="w" if overwrite else "w-", encoding=enc, consolidated=False)
    return path


def open_conditioned_root(path: str | Path):
    """A writable zarr handle to reuse across frames.  See :func:`open_geometry_root`."""
    import zarr
    return zarr.open_group(str(path), mode="r+")


def write_conditioned_frame(path: str | Path, index: int, contrast: np.ndarray,
                            extrapolated: np.ndarray, coverage: np.ndarray,
                            root: Any = None) -> None:
    """Write one conditioned frame in place.  Safe to call concurrently."""
    if contrast.shape != (grid.WORKING_NLAT, grid.WORKING_NLON):
        raise ValueError(f"contrast shape {contrast.shape} is not the working grid")
    if extrapolated.shape != contrast.shape or coverage.shape != contrast.shape:
        raise ValueError("contrast, extrapolated and coverage must share a shape")
    if root is None:
        root = open_conditioned_root(path)
    root[_CONTRAST][index] = contrast.astype("float32")
    root[_EXTRAP][index] = extrapolated.astype(bool)
    root[_COVER][index] = coverage.astype("uint8")


# ------------------------------------------------------------- W5 labels

_LABELS = "labels"


def create_label_cube(path: str | Path, times: Sequence[Any],
                      cells: Sequence[str], *, detector: str = "",
                      detect_hash: str = "", overwrite: bool = False) -> Path:
    """The W5 label cube: one integer label map per frame per ladder cell.

    WHY IT EXISTS.  The W4 catalogue carries centroids, bounding boxes and
    areas -- not pixel masks.  W5's association is footprint overlap (the
    canonical solar rule) and W6's KMAS cross-link is footprint containment,
    so both need the label map.  W4's benchmark solved this by re-detecting
    each frame it looked at; W5 would have to re-detect once per frame pair
    per track set, which is why the maps are materialised once here.

    LIKE THE GEOMETRY CUBE, THIS IS DERIVED AND NOT PRIMARY.  Every array is
    exactly what ``detect.baseline.detect`` (or ``detect.adaptive``) returns
    for that frame and cell, and ``verify_w5.py`` re-derives a sample and
    compares bitwise, so the cube cannot drift from the detector that wrote
    the catalogue.

    ``int16`` is deliberate: a frame at the loosest rung holds a few hundred
    objects, far inside the type, and the arrays are overwhelmingly zero so
    they compress hard.  ``uint8`` would silently wrap on a busy frame at the
    loose end of the ladder -- a label 256 becoming label 0 is a region
    becoming background, which no later check would notice.

    A ``cell`` dimension rather than one cube per cell, because the ladder is
    reported across, not chosen from: a statistic that has to open five files
    to see five rungs tends to get computed at one.
    """
    cfg = load_config()
    path = Path(path)
    nt, nc = len(times), len(cells)
    shape = (nt, nc, grid.WORKING_NLAT, grid.WORKING_NLON)

    coords = _coords(times)
    coords["cell"] = np.asarray(list(cells), dtype=object)
    ds = xr.Dataset(
        {_LABELS: (("time", "cell", "lat", "lon"),
                   np.zeros(shape, dtype="int16"))},
        coords=coords,
        attrs=cube_attrs(product="W5 labels", detector=str(detector),
                         detect_section_hash=str(detect_hash)),
    )
    ds[_LABELS].attrs.update(
        long_name="connected-component label, undoubled, 1-based",
        note=("0 is background.  Labels are per (frame, cell) and are "
              "REASSIGNED every frame -- they carry no identity.  Identity "
              "lives in the lineage graph; conflating the two is exactly the "
              "mistake OUTLINE records about per-epoch EUV catalogues, whose "
              "labels are connected-component indices reassigned every "
              "epoch."),
    )

    t_chunk = int(cfg.storage["chunk"][0])
    enc = {_LABELS: {"chunks": (t_chunk, 1, grid.WORKING_NLAT,
                                grid.WORKING_NLON)}}
    ds.to_zarr(path, mode="w" if overwrite else "w-", encoding=enc,
               consolidated=False)
    return path


def open_label_root(path: str | Path):
    """A writable zarr handle to reuse across frames.  See :func:`open_geometry_root`."""
    import zarr
    return zarr.open_group(str(path), mode="r+")


def write_label_frame(path: str | Path, index: int, cell_index: int,
                      labels: np.ndarray, root: Any = None) -> None:
    """Write one frame's label map for one cell.  Safe to call concurrently."""
    if labels.shape != (grid.WORKING_NLAT, grid.WORKING_NLON):
        raise ValueError(f"labels shape {labels.shape} is not the working grid")
    hi = int(labels.max()) if labels.size else 0
    if hi > np.iinfo("int16").max:
        raise ValueError(
            f"frame {index} cell {cell_index} has {hi} objects, which does "
            "not fit in int16; a wrapped label is a region turning into "
            "background and nothing downstream would catch it")
    if root is None:
        root = open_label_root(path)
    root[_LABELS][index, cell_index] = labels.astype("int16")
