#!/usr/bin/env python
"""Build the real-data test fixture from downloaded native FITS frames.

Three consecutive science-window frames, reduced to 1.0 deg/px so they are
small enough to commit (~260 kB each), plus each frame's VERBATIM primary
header.  The headers matter as much as the data: they are what lets the test
suite assert that the known-bad WCS (defect D1) is still present, so that if
the archive is ever reprocessed with a correct WCS we find out through a
failing test rather than through a silent 180-degree longitude shift.

Usage:  make_real_fixture.py <downloaded_dir> [--outdir ...]

The downloaded directory is treated as untrusted input: only paths passed on
the command line are read, and nothing in it is executed.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from stereo_butterflai import grid                                  # noqa: E402
from stereo_butterflai.io import fits_map, naming                   # noqa: E402
from stereo_butterflai.provenance import file_sha256                # noqa: E402

FIXTURE_DIR = Path(__file__).resolve().parent.parent / "tests" / "fixtures" / "real"
FIXTURE_BLOCK = 10          # 0.1 -> 1.0 deg/px  (3600/10 = 360, 1800/10 = 180)
FIXTURE_NLON, FIXTURE_NLAT = 360, 180
ARCHIVE = "https://solar.jhuapl.edu/secchi/jpl/euvisdo_maps_carrington/304fits/"


def fixture_lat() -> np.ndarray:
    return (np.arange(FIXTURE_NLAT) * FIXTURE_BLOCK - grid.LAT_ZERO_ROW
            + (FIXTURE_BLOCK - 1) / 2) * grid.NATIVE_D


def fixture_lon() -> np.ndarray:
    return (np.arange(FIXTURE_NLON) * FIXTURE_BLOCK
            + (FIXTURE_BLOCK - 1) / 2) * grid.NATIVE_D


def reduce_for_fixture(arr: np.ndarray) -> np.ndarray:
    """Same edge rule as the production reduction, with block = 10."""
    import warnings
    from stereo_butterflai.reduce import trim_native
    t = trim_native(arr)
    ny, nx = t.shape
    shaped = t.reshape(ny // FIXTURE_BLOCK, FIXTURE_BLOCK,
                       nx // FIXTURE_BLOCK, FIXTURE_BLOCK)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean(shaped, axis=(1, 3)).astype("float32")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("srcdir", type=Path, help="directory holding the downloaded .fts files")
    ap.add_argument("--outdir", type=Path, default=FIXTURE_DIR)
    a = ap.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)

    files = sorted(a.srcdir.glob("*_304.fts"))
    if not files:
        print(f"no *_304.fts in {a.srcdir}", file=sys.stderr)
        return 2

    entries, stack = [], []
    for f in files:
        t_obs, wave = naming.parse_frame_name(f)
        data, header = fits_map.read_native(f)
        small = reduce_for_fixture(data)
        stack.append(small)

        # The verbatim 2880-byte header blocks, exactly as served.
        raw = f.read_bytes()
        end = raw.find(b"END" + b" " * 77) + 80
        nblocks = -(-end // 2880)
        (a.outdir / (f.stem + ".hdr")).write_bytes(raw[: nblocks * 2880])

        entries.append({
            "name": f.name,
            "url": ARCHIVE + f.name,
            "t_obs": t_obs.isoformat(),
            "wavelength": wave,
            "source_bytes": len(raw),
            "source_sha256": file_sha256(f),
            "native_shape": list(data.shape),
            "native_nan_frac": fits_map.nan_fraction(data),
            "native_quiet_sun": fits_map.quiet_sun_level(data, lat_limit=60.0),
            "native_lon_gap_frac": fits_map.longitude_gap_fraction(data),
            "wcs_is_known_bad": fits_map.wcs_is_known_bad(header),
            "header_DATE": str(header.get("DATE", "")),
            "header_has_DATE_OBS": "DATE-OBS" in header,
            "header_has_BUNIT": "BUNIT" in header,
        })
        print(f"{f.name}: quiet-Sun {entries[-1]['native_quiet_sun']:.0f} DN/s, "
              f"NaN {100*entries[-1]['native_nan_frac']:.2f}%, "
              f"lon gap {100*entries[-1]['native_lon_gap_frac']:.2f}%")

    np.savez_compressed(
        a.outdir / "frames_1deg.npz",
        data=np.stack(stack),
        lat=fixture_lat(), lon=fixture_lon(),
        t_obs=np.array([e["t_obs"] for e in entries]),
    )
    (a.outdir / "frames_1deg.json").write_text(
        json.dumps({"block": FIXTURE_BLOCK, "shape": [len(stack), FIXTURE_NLAT, FIXTURE_NLON],
                    "retrieved_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
                    "frames": entries}, indent=2) + "\n")
    print("wrote", a.outdir / "frames_1deg.npz")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
