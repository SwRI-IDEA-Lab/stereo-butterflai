#!/usr/bin/env python
"""Print every project convention for eyeball check.  Reads nothing, writes nothing.

Run this when you are about to write code that touches coordinates, and when
you suspect something downstream has drifted.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from stereo_butterflai import grid, resources                  # noqa: E402
from stereo_butterflai.config import config_hash, load_config  # noqa: E402

T_REF = "2012-03-01T00:06:15"


def main() -> int:
    cfg = load_config()
    print(f"=== {cfg.project}  config v{cfg.config_version}  "
          f"hash {config_hash(cfg.raw)[:12]} ===\n")

    print(resources.budget_line())
    print(f"  data root -> {cfg.path('cubes').parent}   (must be on /d0)\n")

    print("--- grid -------------------------------------------------------")
    print(f"  native   {grid.NATIVE_NLAT} x {grid.NATIVE_NLON} @ {grid.NATIVE_D} deg/px")
    print(f"           lat = (row - {grid.LAT_ZERO_ROW}) * {grid.NATIVE_D}   "
          f"[{grid.native_lat()[0]:+.1f} .. {grid.native_lat()[-1]:+.1f}]")
    print(f"           lon = col * {grid.NATIVE_D}                 "
          f"[{grid.native_lon()[0]:.1f} .. {grid.native_lon()[-1]:.1f}]")
    print("           ^ hard-coded; the FITS WCS is WRONG ON BOTH AXES (D1)")
    wl, wo = grid.working_lat(), grid.working_lon()
    print(f"  working  {grid.WORKING_NLAT} x {grid.WORKING_NLON} @ {grid.WORKING_D} deg/px "
          f"(block {grid.BLOCK})")
    print(f"           lat [{wl[0]:+.2f} .. {wl[-1]:+.2f}]   lon [{wo[0]:.2f} .. {wo[-1]:.2f}]")
    print(f"           edge rule: drop native col {grid.NATIVE_NLON - 1} "
          f"(duplicate meridian) and row {grid.NATIVE_NLAT - 1} (+90 pole)")
    lat2d = np.repeat(wl[:, None], grid.WORKING_NLON, axis=1)
    tot = grid.cell_area_deg2(lat2d).sum()
    print(f"  area     sum of cos-weighted cells = {tot:.3f} deg^2 "
          f"(sphere {grid.SPHERE_DEG2:.3f}, rel {abs(tot/grid.SPHERE_DEG2-1):.2e})")
    print(f"  wrap     lon_delta(1, 359) = {grid.lon_delta(1.0, 359.0):+.1f} deg "
          "(NOT 358)\n")

    print("--- sub-observer longitude at " + T_REF + " ------------------")
    a, b, c = grid.L0(T_REF), grid.L0_closed_form(T_REF), 48.4
    print(f"  sunpy.coordinates.sun.L0 : {a:6.2f}  <- AUTHORITATIVE")
    print(f"  closed form              : {b:6.2f}  <- cross-check only")
    print(f"  burned-in PNG marker     : {c:6.2f}  <- notes, section 10")
    print(f"  spread {max(a,b,c)-min(a,b,c):.2f} deg -- defect D9, RESOLVE IN W2\n")

    print("--- spacecraft sign (easy to get backwards) --------------------")
    print("  STEREO-A LEADS Earth -> sub-A at HIGHER Carrington lon than L0")
    print("  STEREO-B trails      -> sub-B at LOWER  Carrington lon than L0")
    print(f"  {grid.SUB_SPACECRAFT_SIGN}\n")

    print("--- pre-registered (changing any of this changes the hash) -----")
    p = cfg.preregistered
    print(f"  threshold ladder : {list(p.threshold_ladder)} x per-frame quiet-Sun median")
    print(f"  min area         : {list(p.min_area_deg2)} deg^2")
    print(f"  rotation laws    : {list(p.rotation_laws)}  (ref: {p.reference_rotation})")
    print("                     coefficients come from sunpy, not transcribed:")
    try:
        import astropy.units as u
        from sunpy.sun.models import differential_rotation as dr
        for name in p.rotation_laws:
            v = dr(1 * u.day, 0 * u.deg, model=name).to_value(u.deg)
            print(f"                       {name:10s} {v:8.4f} deg/day at the equator")
    except Exception as exc:                                   # pragma: no cover
        print(f"                       (sunpy lookup failed: {exc})")
    print("  USED FOR PREDICTION IN THE TRACKER ONLY -- never fitted to the")
    print("  data the longitude statistic is then computed on.\n")

    print("--- eras -------------------------------------------------------")
    for name, e in cfg.era.items():
        gap = "" if e.longitude_gap is None else f"  gap {100*e.longitude_gap:5.2f}%"
        mask = "  [needs mask]" if e.requires_mask else ""
        print(f"  {name:13s} {e.start} .. {e.end}{gap}{mask}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
