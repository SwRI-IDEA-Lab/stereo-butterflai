"""Decode the observing geometry burned into the PNG product's annotations.

The PNG synchronic maps carry, in pure white (palette index 255) on a
background that never reaches 255: NOAA active-region numbers with ``+``
position markers, a ``Stereo A``/``Stereo B`` label each with an isolated dot
at its sub-spacecraft point, and a ring-and-cross at the sub-Earth point.
That is a free, INDEPENDENT measurement of the observing geometry -- made by
the data provider's own pipeline, not by ours -- which is why W2 reads a
handful of frames even though SPICE and Horizons already agree.

TWO LOOSE ENDS CLOSE HERE, both recorded in OUTLINE.md section 8 and the
research notes section 10:

* **Which component is the sub-Earth symbol -- SETTLED.**  The notes had two
  candidates 6.5 deg apart on 2012-06-01 and could not choose.  Scored against
  a validated ephemeris, the answer is that ALL THREE sub-observer points are
  marked by the same thing: a small 2-3 px DOT, not the ring-and-cross.  On
  2011-02-01 the three dots sit 0.63, 0.66 and 0.56 deg from the SPICE
  longitudes of Earth, STEREO-A and STEREO-B -- under two PNG pixels, which is
  the reading accuracy of a 0.36 deg/px image.  The ring-and-cross that the
  notes suspected sits 6.05 deg away and is something else.
  One drawing convention worth knowing: the Earth dot is placed on the EQUATOR
  (lat 0.00) rather than at B0, while the two spacecraft dots do track their
  sub-observer latitude.  So the Earth marker constrains longitude only.
* **The 48.4 deg marker reading** that ``tests/test_ephemeris.py`` pins as one
  leg of defect D9.

READ THE LABEL LETTER; DO NOT INFER A-FROM-B BY POSITION.  "Stereo A" and
"Stereo B" are both 8 glyphs, and the notes record taking a dot at lon 156.1
against L0 = 272.4 for A when it was B.  The sign convention
(``grid.SUB_SPACECRAFT_SIGN``) is a thing to TEST with this module, so it must
not be an input to it.

PNG GEOMETRY IS DETECTED, NOT ASSUMED.  The research notes recorded the map
panel as rows 7..502 and cols 49..1043, and that is pinned in :data:`PANEL` --
but the axis frame is itself drawn in annotation white, so every file can be
measured instead: the frame lines are the rows and columns that are almost
entirely white.  :func:`detect_panel` finds them and :func:`decode_frame`
reports whether they match the pinned value, so a reprocessed PNG product
fails loudly rather than shifting every marker by a few degrees.

Degrees per pixel come from the FRAME positions, not the interior width:
``lat = 90 - (row - r_top) * 180 / (r_bot - r_top)`` and
``lon = (col - c_left) * 360 / (c_right - c_left)``, which puts the frame
lines exactly on +/-90 and on 0/360.

NOTE ON FORMAT.  The archive serves these as RGB, not as palette images, so
the annotation test is "pure white in all three channels".  The notes
described an indexed product; both are handled.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from .. import grid

__all__ = ["PANEL", "FRAME", "ANNOTATION_INDEX", "read_image", "annotation_mask",
           "detect_panel", "components", "marker_lonlat", "classify_components",
           "decode_frame"]

#: Map panel INTERIOR, inclusive, as the research notes recorded it:
#: (row0, row1, col0, col1).
PANEL = (7, 502, 49, 1043)

#: The axis frame lines that bound it: (row_top, row_bottom, col_left,
#: col_right).  These are the lines that sit exactly on lat +/-90 and lon
#: 0/360, so they and not the interior set the degrees per pixel.
FRAME = (6, 503, 48, 1044)

#: Annotation is pure white: palette index 255, or 255 in all three channels.
ANNOTATION_INDEX = 255


def read_image(path: str | Path) -> np.ndarray:
    """The PNG as an array: ``(H, W)`` if indexed, ``(H, W, 3)`` if RGB.

    The archive serves RGB; the notes described an indexed product.  Both are
    returned as-is and :func:`annotation_mask` handles either, rather than
    converting one into the other and inventing a palette.
    """
    from PIL import Image

    with Image.open(path) as im:
        if im.mode == "P":
            return np.asarray(im, dtype=np.uint8)
        return np.asarray(im.convert("RGB"), dtype=np.uint8)


def annotation_mask(arr: np.ndarray) -> np.ndarray:
    """Pixels that are annotation rather than data: pure white.

    The data never reaches 255 in all channels at once, which is what makes
    this an exact test rather than a threshold.
    """
    if arr.ndim == 2:
        return arr == ANNOTATION_INDEX
    return (arr[..., :3] == ANNOTATION_INDEX).all(axis=-1)


def detect_panel(mask: np.ndarray, frac: float = 0.4) -> tuple[int, int, int, int]:
    """Find the axis frame: the rows and columns that are mostly white.

    Returns ``(row_top, row_bottom, col_left, col_right)``.  Raises if there
    are not exactly two of each, because a silent fallback to the pinned
    constants on a reprocessed product is how every marker moves a few degrees
    without anyone noticing.
    """
    rows = np.flatnonzero(mask.mean(axis=1) > frac)
    cols = np.flatnonzero(mask.mean(axis=0) > frac)
    if len(rows) != 2 or len(cols) != 2:
        raise ValueError(
            f"expected exactly 2 frame rows and 2 frame columns, found "
            f"{len(rows)} and {len(cols)}: {rows.tolist()}, {cols.tolist()}"
        )
    return int(rows[0]), int(rows[1]), int(cols[0]), int(cols[1])


def components(mask: np.ndarray) -> list[dict[str, Any]]:
    """Connected components of the annotation mask, with shape descriptors."""
    from scipy import ndimage

    lab, n = ndimage.label(mask)
    out = []
    for i, sl in enumerate(ndimage.find_objects(lab), start=1):
        rows, cols = sl
        sub = lab[sl] == i
        out.append({
            "id": i,
            "row0": rows.start, "row1": rows.stop - 1,
            "col0": cols.start, "col1": cols.stop - 1,
            "h": rows.stop - rows.start, "w": cols.stop - cols.start,
            "npix": int(sub.sum()),
            "fill": float(sub.mean()),
            "row_c": float(rows.start + (rows.stop - 1 - rows.start) / 2),
            "col_c": float(cols.start + (cols.stop - 1 - cols.start) / 2),
        })
    return out


def marker_lonlat(row: float, col: float,
                  frame: tuple[int, int, int, int] | None = None
                  ) -> tuple[float, float]:
    """Panel pixel -> (Carrington longitude, latitude) in degrees.

    The PNG grid is NOT this project's grid: ~0.36 deg/px against 0.4, and a
    latitude axis that runs the other way.  Scale comes from the FRAME lines,
    which sit on lat +/-90 and lon 0/360 exactly.  Longitude is wrapped
    through ``grid.wrap_lon`` so the result is in the project's convention.
    """
    rt, rb, cl, cr = frame if frame is not None else FRAME
    lat = 90.0 - (row - rt) * 180.0 / (rb - rt)
    lon = (col - cl) * 360.0 / (cr - cl)
    return float(grid.wrap_lon(lon)), float(lat)


def classify_components(comps: list[dict[str, Any]],
                        panel: tuple[int, int, int, int] | None = None
                        ) -> dict[str, list[dict[str, Any]]]:
    """Sort annotation components into the shape families the notes describe.

    Deliberately loose: the families are reported with their measurements so
    a caller can score candidates against an ephemeris, rather than this
    function deciding and hiding the alternatives.  The sub-Earth symbol in
    particular is returned as a LIST of candidates, because which component it
    is was an open question (OUTLINE section 8) and the answer is a
    measurement, not a constant.
    """
    r0, r1, c0, c1 = panel if panel is not None else PANEL
    inside = [c for c in comps
              if r0 <= c["row_c"] <= r1 and c0 <= c["col_c"] <= c1]
    out: dict[str, list[dict[str, Any]]] = {
        "ticks": [], "plus": [], "glyph": [], "dot": [], "ring_candidates": [],
    }
    for c in inside:
        h, w = c["h"], c["w"]
        if w == 1 and h >= 9:
            out["ticks"].append(c)
        elif 7 <= h <= 11 and 7 <= w <= 11 and c["fill"] < 0.45:
            out["plus"].append(c)
        elif h <= 3 and w <= 3:
            out["dot"].append(c)
        elif 8 <= h <= 13 and 8 <= w <= 13:
            out["ring_candidates"].append(c)
        elif 7 <= h <= 12 and 2 <= w <= 9:
            out["glyph"].append(c)
    # A ring-and-cross is also plus-shaped; keep both readings rather than
    # forcing a choice the data has not yet justified.
    out["ring_candidates"].extend(c for c in out["plus"] if c["npix"] >= 20)
    return out


def decode_frame(path: str | Path) -> dict[str, Any]:
    """Everything the annotation layer of one PNG says about geometry.

    Returns the raw families with each component's (lon, lat), so the caller
    scores them against an ephemeris.  No identification is made here: this
    module measures, ``verify_w2.py`` adjudicates.
    """
    arr = read_image(path)
    mask = annotation_mask(arr)
    frame = detect_panel(mask)
    panel = (frame[0] + 1, frame[1] - 1, frame[2] + 1, frame[3] - 1)
    comps = components(mask)
    fams = classify_components(comps, panel)
    for name, items in fams.items():
        for c in items:
            c["lon"], c["lat"] = marker_lonlat(c["row_c"], c["col_c"], frame)
    return {"path": str(path), "shape": arr.shape[:2],
            "n_annotation_px": int(mask.sum()),
            "frame": frame, "panel": panel,
            "frame_matches_notes": bool(frame == FRAME),
            "families": fams}
