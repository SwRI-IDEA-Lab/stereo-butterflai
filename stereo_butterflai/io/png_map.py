"""The PNG synchronic maps as a MONOTONE intensity proxy -- never as DN/s.

WHY THIS EXISTS.  The FITS archive is **304 A only**; 171, 195 and 284 exist
only as PNGs (OUTLINE section 2, and the scoping notes' Q3: "no FITS version
of the 6-hour `m360` PNG families and none of the 195/284 A maps").  The one
signal most likely to separate two blended active-region cores is temperature
-- 1.4 MK (195) and 1.8 MK (284) against chromospheric 304 -- so the channels
are worth having even in a byte-scaled product.  The PNGs are also **6-hourly
against the FITS' 12**, which doubles the sampling across an emergence rise.

WHAT TRANSFERS, AND WHAT MUST NEVER BE QUOTED.  The product is 8-bit and
byte-scaled **per frame**, and the PNG -> DN/s inverse was never pinned
because ``scc_bytscl.pro`` and ``ssc_aia_304_factor.dat`` were 404 on the SSW
mirror (defect D5, still open).  So the decoded index is a monotone function
of intensity with an unknown and frame-dependent scale.  Therefore:

* **Transfers**: whether a saddle exists and where it is; which of two maxima
  is higher; a persistence expressed as a **within-frame percentile**; the
  shape of a time series up to a monotone warp.
* **Does not transfer, and is never quoted**: any depth, contrast, ratio or
  persistence in physical units; any comparison of levels between two frames;
  anything the pre-registered threshold ladder would multiply.

``detect/topology.py`` is built so the first list is exactly what it returns
from a monotone-invariant sweep, and ``percentile_of`` there is the other half
of this rule.

THE DECODE IS EXACT, AND NEEDS NO EXTERNAL COLOUR TABLE.  The archive serves
RGB, not palette images (W2 report section 6 found this).  But the table is a
**255-entry monotone heat ramp**: ordering the distinct triples in a frame by
R+G+B leaves every individual channel non-decreasing, which is verified on
every decode rather than assumed.  That recovers the index exactly and is why
D5's missing file does not block this -- it blocks the *calibration*, not the
*inversion*.

TWO SENTINELS, AND THE SECOND IS DEFECT D29'S LESSON.  ``index == 255`` (pure
white) is annotation.  ``index == 0`` is **no coverage, not darkness** -- it
is the same class of trap as a KMAS no-group day written as a group at the
origin: a sentinel wearing a valid value's clothes.  It is identified by the
conjunction of palette index and panel position and returned as NaN, never as
a dark pixel, because a dark pixel would read as a saddle exactly where the
instrument stopped looking.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .. import grid
from ..geometry import png_markers as pm

__all__ = ["CHANNELS", "SERVED", "PanelDecode", "decode", "to_working_grid",
           "sample_at", "parse_png_name"]

#: The channels the synchronic EUV-AIA family publishes, with their nominal
#: temperatures.  Ordered cool -> hot, which is the axis Arm D reports along:
#: three unrelated channels are three points, a temperature sequence is a
#: trend.
#:
#: **171 is listed but is NOT served.**  ``EUV_synchronic/euvi_aia/`` holds
#: 195, 284 and 304 only; ``euvi_aia/171/`` is a 404.  It stays in this table
#: because the decoder works on any channel and because a reader comparing
#: this project with an AIA study needs the rung to be visibly absent rather
#: than silently missing -- but nothing in this project may fetch it.  Use
#: ``_w6b_common.png_channels`` for what actually exists.
CHANNELS: dict[int, float] = {304: 0.08e6, 171: 1.0e6, 195: 1.4e6, 284: 1.8e6}

#: What the archive actually serves, in cool -> hot order.
SERVED: tuple[int, ...] = (304, 195, 284)


class PanelDecode:
    """A decoded map panel and what was discarded to get it.

    ``index`` is float with NaN where there is no data, so every downstream
    statistic inherits the no-data answer instead of recomputing it -- the
    rule hard rule 13 states for the conditioned cube, applied to a different
    product.
    """

    __slots__ = ("index", "n_levels", "frac_annotation", "frac_no_coverage",
                 "wavelength", "t_obs", "path")

    def __init__(self, index, n_levels, frac_annotation, frac_no_coverage,
                 wavelength=None, t_obs=None, path=None):
        self.index = index
        self.n_levels = n_levels
        self.frac_annotation = frac_annotation
        self.frac_no_coverage = frac_no_coverage
        self.wavelength = wavelength
        self.t_obs = t_obs
        self.path = path


def parse_png_name(name: str) -> dict:
    """``m360_YYYYMMDD_HHMMSS_WWW.png`` -> its timestamp and wavelength.

    The filename is the only time stamp, exactly as for the FITS (defect D2),
    and the scoping notes warn it is the **actual observation time of the
    chosen EUVI image**, not a nominal 00/06/12/18 grid point.  Never
    synthesise a 6-hour grid and assume frames sit on it.
    """
    import re

    m = re.fullmatch(r"m360_(\d{8})_(\d{6})_(\d{3})\.png", Path(name).name)
    if m is None:
        raise ValueError(f"not an m360 PNG name: {name!r}")
    d, t, w = m.groups()
    import pandas as pd
    return {"t_obs": pd.Timestamp(f"{d}T{t}", tz="UTC"), "wavelength": int(w),
            "name": Path(name).name}


def _invert_palette(rgb: np.ndarray) -> np.ndarray:
    """RGB panel -> palette index, by sorting the frame's own distinct colours.

    Raises if the table is not monotone, rather than returning a plausible
    wrong answer: a non-monotone colour table would scramble the intensity
    ORDER, which is the one property this whole module rests on.
    """
    # Pack the triple into one int32 and take np.unique on a 1-D array.
    # np.unique(axis=0) over half a million rows is a lexsort of a record
    # view and costs seconds per frame -- enough to make verifying the whole
    # mirror a multi-hour job.  The packing is exact for 8-bit channels and
    # the unpacking below restores the same table in the same order.
    f = rgb.reshape(-1, 3).astype(np.int32)
    packed = (f[:, 0] << 16) | (f[:, 1] << 8) | f[:, 2]
    keys, inv = np.unique(packed, return_inverse=True)
    cols = np.stack([(keys >> 16) & 0xFF, (keys >> 8) & 0xFF, keys & 0xFF],
                    axis=1).astype(np.int16)
    order = np.argsort(cols.sum(axis=1), kind="stable")
    table = cols[order]
    step = np.diff(table, axis=0)
    if (step < 0).any():
        bad = int((step < 0).any(axis=1).sum())
        raise ValueError(
            f"the colour table is not monotone: {bad} of {len(table) - 1} "
            "steps decrease in some channel.  Sorting by brightness would "
            "then scramble the intensity order, and every saddle and ranking "
            "this module reports would be wrong.  Do not 'fix' this by "
            "sorting differently -- find the real palette.")
    rank = np.empty(len(cols), dtype=np.int32)
    rank[order] = np.arange(len(cols), dtype=np.int32)
    return rank[inv].reshape(rgb.shape[:2]), len(cols)


def decode(path: str | Path, *, panel: tuple[int, int, int, int] | None = None
           ) -> PanelDecode:
    """One PNG -> a float index map over the map panel, NaN where no data."""
    arr = pm.read_image(path)
    r0, r1, c0, c1 = panel if panel is not None else pm.PANEL
    if arr.ndim == 2:                     # already indexed
        idx = arr[r0:r1, c0:c1].astype(np.int32)
        n_levels = int(np.unique(idx).size)
        white = idx == pm.ANNOTATION_INDEX
    else:
        sub = arr[r0:r1, c0:c1, :3]
        white = (sub == pm.ANNOTATION_INDEX).all(axis=-1)
        idx, n_levels = _invert_palette(sub)

    out = idx.astype(np.float64)
    # Sentinel one: annotation burned into the panel (axis ticks, labels).
    out[white] = np.nan
    # Sentinel two (D29's lesson): the darkest index is NO COVERAGE, not a
    # dark pixel.  Treating it as an intensity would put a saddle wherever the
    # compositor had no observer.
    no_cov = idx == 0
    out[no_cov] = np.nan

    meta = {}
    try:
        meta = parse_png_name(Path(path).name)
    except ValueError:
        pass
    return PanelDecode(out, n_levels, float(white.mean()),
                       float(no_cov.mean()), meta.get("wavelength"),
                       meta.get("t_obs"), str(path))


def to_working_grid(index: np.ndarray, *,
                    frame: tuple[int, int, int, int] | None = None
                    ) -> np.ndarray:
    """Panel -> this project's 0.4 deg/px grid, by nearest neighbour.

    **Nearest neighbour on purpose.**  The PNG is ~0.362 deg/px against our
    0.4, so this is a mild resample either way -- but interpolation would
    average across NaN edges and invent intensities between palette levels,
    and an invented level is an invented saddle.  Nearest preserves the value
    set exactly, which is what keeps the decode monotone-invariant.

    The latitude axis runs the other way in the PNG, which ``marker_lonlat``
    already encodes; this inverts that mapping rather than restating it.
    """
    rt, rb, cl, cr = frame if frame is not None else pm.FRAME
    r0, r1, c0, c1 = pm.PANEL
    lat = grid.working_lat()
    lon = grid.working_lon()

    # Invert marker_lonlat: lat = 90 - (row - rt)*180/(rb - rt)
    rows = rt + (90.0 - lat) * (rb - rt) / 180.0
    cols = cl + lon * (cr - cl) / 360.0
    ri = np.rint(rows).astype(int) - r0
    ci = np.rint(cols).astype(int) - c0

    nr, nc = index.shape
    ci = np.mod(ci, nc)                    # longitude wraps; latitude does not
    ok = (ri >= 0) & (ri < nr)
    out = np.full((lat.size, lon.size), np.nan)
    out[ok, :] = index[ri[ok][:, None], ci[None, :]]
    return out


def sample_at(index: np.ndarray, lon, lat, *,
              frame: tuple[int, int, int, int] | None = None) -> np.ndarray:
    """The panel value under each (lon, lat), NaN outside the panel.

    Sampling the PNG directly at a position avoids resampling the whole map
    when only a handful of points are wanted -- the same reasoning that makes
    W6 read geometry at a sunspot group's own pixel rather than at a matched
    object's centroid.
    """
    rt, rb, cl, cr = frame if frame is not None else pm.FRAME
    r0, r1, c0, c1 = pm.PANEL
    lon = grid.wrap_lon(np.atleast_1d(np.asarray(lon, dtype=float)))
    lat = np.atleast_1d(np.asarray(lat, dtype=float))
    ri = np.rint(rt + (90.0 - lat) * (rb - rt) / 180.0).astype(int) - r0
    ci = np.rint(cl + lon * (cr - cl) / 360.0).astype(int) - c0
    nr, nc = index.shape
    ci = np.mod(ci, nc)
    out = np.full(lat.shape, np.nan)
    ok = (ri >= 0) & (ri < nr)
    out[ok] = index[ri[ok], ci[ok]]
    return out
