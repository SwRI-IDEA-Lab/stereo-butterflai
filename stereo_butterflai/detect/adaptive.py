"""The gated upgrade: an adaptive ``mu + k*sigma`` threshold, per frame.

PRE-REGISTERED in ``preregistered.detection.upgrade``, committed in c6e18a3
BEFORE ``pipelines/test_h1_upgrade.py`` was first run, so the config hash in
the manifest is the evidence that neither the k-ladder nor the promotion rule
was chosen after seeing an answer.

WHERE THE RULE COMES FROM, AND WHERE IT DOES NOT.  The published source is

    Jha, Upton, Leka, Chen, Zhao, Hess Webber, Ugarte-Urra & Jain,
    "A Probabilistic Framework for Incorporating Helioseismic Far-Side Active
    Regions into SFT Models", arXiv:2609.00225 (accepted, ApJS),
    section IV.1: "the final threshold T:=mu+k*sigma is sensitive enough to
    isolate ar", with "a tuning parameter found to be k=5 for hifarM and
    k=3 for EUV 304 Å".

It is NOT Hamada et al. 2024 (ApJ 977, 85).  That paper -- the dataset paper
for the same 304 A synchronic maps, and this project's data provenance
reference -- thresholds each map at the interface of a bimodal pixel
distribution and states no sigma multiplier at all.  OUTLINE and the W4 plan
both named the wrong one of the two; defect D24 records the correction.  Three
consequences the report must carry rather than bury:

* **k = 3 is published; 2.5 and 3.5 are this project's own bracket.**  The
  pre-registered ladder straddles the published value so the result is not
  one number's worth of luck.
* **The published statistic is iteratively sigma-clipped**, via
  ``astropy.stats.sigma_clipped_stats``, "the iterative sigma-clipping
  method", for "resistance to outliers".  The pre-registration names plain
  moments, so plain moments DECIDE.  :func:`field_stats` computes the clipped
  pair too and the pipeline reports it beside -- the ``sigma_empirical``
  precedent: reported, never substituted.
* **The published minimum area is ~120 MSH** -- about 2.5 deg^2 on the sphere
  -- which sits BELOW both of this project's pre-registered floors (4 and
  15 deg^2).  The area floors are not taken from that paper and are not
  changed to match it.

What transfers is the threshold's FORM.  The paper detects on the far-side
portion of composite 304 A maps, with no wrap-around handling of any kind and
no multi-channel vote; this is a reimplementation of one published rule, on a
different product, not the authors' pipeline.

TWO RULES THIS MODULE INHERITS UNCHANGED.

* **The morphology is the baseline's**, called through
  ``baseline.detect(..., absolute=level)``.  There is ONE detector: the
  upgrade changes how the level is chosen and nothing else, so a gate
  difference between the two is attributable to the threshold policy alone.
* **No DN/s floor is applied here** (defect D16, hard rule 13).  The
  conditioned field is dimensionless and of order 1; the floor is 10 DN/s.
  The no-data question is answered UPSTREAM -- ``conditioned_frame_q``
  propagates ``_mask_low``'s NaN -- and this module reads that NaN and nothing
  else.  A caller handing it a RAW DN/s frame must mask it first.
"""

from __future__ import annotations

import numpy as np

from .. import grid
from . import baseline

__all__ = ["field_stats", "adaptive_level", "detect_adaptive", "msh_to_deg2"]

#: deg^2 in one solar hemisphere: half of the sphere's 4*pi sr in square
#: degrees.  Only used to put the published 120 MSH floor on this project's
#: scale in the report; nothing detects with it.
HEMISPHERE_DEG2 = 0.5 * 4.0 * np.pi * (180.0 / np.pi) ** 2


def msh_to_deg2(msh: float) -> float:
    """Millionths of a solar hemisphere -> deg^2 on the sphere."""
    return float(msh) * 1e-6 * HEMISPHERE_DEG2


def field_stats(field: np.ndarray, *, lat_limit: float = 60.0,
                sigma_clip: float | None = None,
                max_iter: int = 20) -> dict[str, float]:
    """Mean and standard deviation of ``field`` over ``|lat| <= lat_limit``.

    Only finite pixels count.  NaN is the no-data answer the upstream
    conditioning already gave (hard rule 10), so there is nothing to re-decide
    here -- and nothing to apply a DN/s floor to (D16).

    ``sigma_clip=None`` gives the PRE-REGISTERED plain moments.  A float runs
    the published iterative clip at that half-width, rejecting points outside
    ``[mu - c*sd, mu + c*sd]`` and recomputing until an iteration rejects
    nothing; it is a DIAGNOSTIC and is never what the gate scores.

    Returns ``mu``, ``sd``, ``n`` (pixels used) and ``n_clipped``.
    """
    band = np.abs(grid.working_lat()) <= float(lat_limit)
    v = np.asarray(field, dtype="float64")[..., band, :].ravel()
    v = v[np.isfinite(v)]
    n0 = v.size
    if n0 == 0:
        return {"mu": float("nan"), "sd": float("nan"), "n": 0, "n_clipped": 0}
    if sigma_clip is not None:
        c = float(sigma_clip)
        for _ in range(int(max_iter)):
            mu, sd = float(np.mean(v)), float(np.std(v))
            if not np.isfinite(sd) or sd <= 0.0:
                break
            keep = np.abs(v - mu) <= c * sd
            if keep.all():
                break
            v = v[keep]
            if v.size < 2:
                break
    return {"mu": float(np.mean(v)), "sd": float(np.std(v)),
            "n": int(v.size), "n_clipped": int(n0 - v.size)}


def adaptive_level(field: np.ndarray, k: float, *, lat_limit: float = 60.0,
                   sigma_clip: float | None = None) -> float:
    """``mu + k*sd`` of the field's own ``|lat| <= lat_limit`` band.

    Relative by construction (hard rule 2): both moments are measured on THIS
    frame, so a quiet Sun that falls 373 -> 215 DN/s across the series, or a
    conditioned band median of 0.93 rather than 1.0 (D17), moves the level with
    it instead of silently changing what a rung means.
    """
    s = field_stats(field, lat_limit=lat_limit, sigma_clip=sigma_clip)
    return s["mu"] + float(k) * s["sd"]


def detect_adaptive(field: np.ndarray, k: float, min_area_deg2: float, *,
                    lat_limit: float = 60.0, sigma_clip: float | None = None
                    ) -> tuple[np.ndarray, list[float], float]:
    """``(labels, areas, level)`` -- the baseline's morphology, a new level.

    ``baseline.detect``'s ``absolute`` path is used deliberately: the doubling,
    closing, opening, labelling, undoubling and cos(lat)-weighted area floor
    are the SAME code the W3b gate was run on (D12).  ``thr_mult`` is passed as
    NaN so that a future edit which accidentally routes back to the relative
    level fails loudly instead of thresholding at zero.
    """
    level = adaptive_level(field, k, lat_limit=lat_limit,
                           sigma_clip=sigma_clip)
    labels, areas = baseline.detect(field, float("nan"), min_area_deg2,
                                    absolute=level, lat_limit=lat_limit)
    return labels, areas, level
