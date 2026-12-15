"""The baseline detector: relative threshold, wrap-safe morphology, components.

This is W4's seed and W3's instrument.  W3 needs it because the gate is stated
in OBJECT space -- brightness is not the science, detections are -- so the
observer-locked systematic has to be propagated into counts and areas before it
can be judged.  It is deliberately the simplest defensible detector and is
PROVISIONAL: W4 may replace it, and the gate number is then re-measured.

It began as ``_detect`` inside ``tests/test_smoke_end_to_end.py``, which is
where W0 proved the wrap behaviour.  It lives here now so there is ONE
detector: a second copy is a second place for "what counts as an object" to
drift, and this project's whole subject is object identity.

TWO RULES IT EXISTS TO ENFORCE.

* **The threshold is never absolute** (defect D4 / hazard H2).  It is a
  multiple of a reference: the per-frame quiet-Sun median for a raw frame, and
  exactly 1.0 for a conditioned contrast, which is why conditioning leaves the
  pre-registered ladder meaning the same thing.
* **Double first, then morphology, then label, then undouble** (defect D12).
  ``binary_erosion`` treats outside-the-array as background, so an opening run
  on the single-period array eats the boundary columns and disconnects a
  seam-straddling object BEFORE labelling can see it.  Wrap-aware labelling
  cannot then recover it.
"""

from __future__ import annotations

import numpy as np

from .. import grid

__all__ = ["threshold_level", "detect", "object_table"]


def threshold_level(field: np.ndarray, mult: float, *,
                    reference: float | None = None,
                    lat_limit: float = 60.0) -> float:
    """The absolute level a ladder rung means on this field.

    ``reference=None`` measures the field's own quiet Sun -- the median over
    ``|lat| <= lat_limit`` -- which is the pre-registered policy for a raw
    frame.  Pass ``reference=1.0`` for a conditioned contrast, where the quiet
    Sun is unity by construction.
    """
    if reference is None:
        band = np.abs(grid.working_lat()) <= float(lat_limit)
        reference = float(np.nanmedian(field[..., band, :]))
    return float(mult) * float(reference)


def detect(field: np.ndarray, thr_mult: float, min_area_deg2: float, *,
           reference: float | None = None, absolute: float | None = None,
           lat_limit: float = 60.0) -> tuple[np.ndarray, list[float]]:
    """``(labels, areas)`` for one frame.  Areas are cos(lat)-weighted deg^2.

    ``absolute`` overrides the relative level entirely, so the two threshold
    policies can be compared through the SAME pipeline rather than through two
    different ones -- which is how ``tests/test_hazards.py`` shows a fixed
    threshold drifting where the relative one holds.
    """
    from scipy import ndimage

    level = (float(absolute) if absolute is not None
             else threshold_level(field, thr_mult, reference=reference,
                                  lat_limit=lat_limit))
    mask = np.nan_to_num(field, nan=0.0, posinf=0.0, neginf=0.0) > level

    se = np.ones((3, 3))
    doubled = grid.double_longitude(mask)
    doubled = ndimage.binary_opening(ndimage.binary_closing(doubled, se), se)
    labels = grid.undouble_labels(ndimage.label(doubled)[0], grid.WORKING_NLON)

    w = grid.cell_area_deg2(grid.working_lat())[:, None]
    keep, areas = [], {}
    for lab in range(1, labels.max() + 1):
        a = float(np.sum(np.where(labels == lab, w, 0.0)))
        if a >= float(min_area_deg2):
            keep.append(lab)
            areas[lab] = a
    out = np.zeros_like(labels)
    for new, lab in enumerate(keep, start=1):
        out[labels == lab] = new
    return out, [areas[l] for l in keep]


def object_table(labels: np.ndarray, areas: list[float]) -> dict[str, np.ndarray]:
    """Per-object centroid longitude and latitude, plus area.

    The longitude centroid is a CIRCULAR mean: an object straddling the 0/360
    seam has pixels at both ends of the array and a plain arithmetic mean would
    place it at 180 deg, on the opposite side of the Sun.  W3's gate bins
    detections by longitude, so this is not a cosmetic detail.
    """
    lat = grid.working_lat()
    lon = grid.working_lon()
    n = len(areas)
    clat = np.full(n, np.nan)
    clon = np.full(n, np.nan)
    wcell = grid.cell_area_deg2(lat)[:, None]
    for i in range(1, n + 1):
        m = labels == i
        if not m.any():
            continue
        wts = np.broadcast_to(wcell, labels.shape)[m]
        rows, cols = np.nonzero(m)
        clat[i - 1] = float(np.average(lat[rows], weights=wts))
        ang = np.radians(lon[cols])
        clon[i - 1] = float(np.degrees(np.arctan2(
            np.average(np.sin(ang), weights=wts),
            np.average(np.cos(ang), weights=wts))) % 360.0)
    return {"lon": clon, "lat": clat, "area_deg2": np.asarray(areas, dtype=float)}
