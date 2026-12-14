#!/usr/bin/env python
"""Build the synthetic test fixture (and verify it is reproducible).

The synthetic cube is NOT committed -- only this generator and a SHA-256
manifest are, so the repo stays small and drift is still caught.  Run with
``--check`` to regenerate and compare against the committed manifest.

WHY THIS FIXTURE LOOKS LIKE THIS
--------------------------------
Each feature exists to make a specific downstream failure mode a known-answer
test, available before any real data is touched:

  seam blob      a region straddling lon 0/360.  Guards the wrap-around
                 handling (W4) that the entire published literature omits.
  merge / split  two regions that merge then split.  Guards lineage (W5),
                 hazard H3 -- the documented dominant failure mode of every
                 EUV detector.
  birth / death  a region with a finite life.  Guards event definitions (W5)
                 and the track-vs-object separation (W7).
  NaN wedge      a no-coverage gap.  Guards the validity mask and gap handling.
  drifting       quiet-Sun level falling 42% across the 8 frames.  THIS IS
  background     HAZARD H2: a fixed absolute threshold fails this test and a
                 per-frame relative threshold passes it.
  m=3 modulation an observer-locked +/-6% brightness pattern whose three
                 minima sit on three sub-observer longitudes that circulate
                 at the Carrington rate.  THIS IS HAZARD H1, the project's
                 kill criterion, so W3 arrives at its gate with a calibrated
                 instrument rather than meeting the real thing cold.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from stereo_butterflai import grid, resources                      # noqa: E402
from stereo_butterflai.io import store                             # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest  # noqa: E402

SEED = 20261214
N_FRAMES = 8
T0 = np.datetime64("2012-06-01T00:06:00")
CADENCE_H = 12

# --- the known-answer parameters ------------------------------------------
QUIET_SUN_0 = 373.0        # DN/s at frame 0  (the measured 2011-13 level)
# The measured quiet-Sun median falls 373 -> 215 DN/s across the real series
# (a 42% fall, 2011 -> 2020).  The fixture DELIBERATELY COMPRESSES that whole
# drift into its 8 frames: this is a unit test of threshold POLICY, not a
# temporally realistic series, and the ~0.01% a real 4-day span would show
# could not discriminate between the two policies at all.
#
# It is applied as a MULTIPLICATIVE GAIN on the whole frame -- quiet Sun and
# active regions dim together -- because that is what detector degradation
# does, and it is the reason a per-frame relative threshold is the right
# policy.  Modelling it as an additive background shift instead would make the
# relative threshold look WORSE than a fixed one, which is the opposite of the
# truth.
#
# Honest limit of the fixture: the real drift is NOT purely multiplicative.
# The notes record it as part detector degradation and part the
# non-photospheric component of the emission, "so a degradation correction
# alone will not fix it".  The fixture models the multiplicative part, which
# is the part a relative threshold removes.  That H2 survives even a correct
# relative threshold is precisely why it stays a live hazard into W3.
QUIET_SUN_DECAY = 0.42
M3_AMPLITUDE = 0.06        # +/-6% observer-locked modulation -> hazard H1
SUB_OBSERVER_0 = np.array([0.0, 116.0, 237.0])   # Earth, STEREO-A, STEREO-B
CARRINGTON_PERIOD_D = 27.2753

FIXTURE_DIR = Path(__file__).resolve().parent.parent / "tests" / "fixtures" / "synthetic"
MANIFEST = FIXTURE_DIR / "manifest.json"


def _blob(lon0: float, lat0: float, radius: float, amp: float) -> np.ndarray:
    """A circular Gaussian region, wrap-aware in longitude."""
    lon = grid.working_lon()[None, :]
    lat = grid.working_lat()[:, None]
    dlon = grid.lon_delta(lon, lon0) * np.cos(np.radians(lat0))
    dlat = lat - lat0
    return amp * np.exp(-0.5 * (dlon**2 + dlat**2) / radius**2)


def frame_objects(i: int) -> list[dict]:
    """Ground-truth object list for frame ``i``.

    Object 1  seam-straddling, static at lon 2 deg.
    Object 2  approaches object 3, MERGES at frame 4, SPLITS again at frame 6.
    Object 3  the merge partner.
    Object 4  BORN at frame 2, DIES after frame 5.
    """
    objs = [dict(gt_id=1, lon=2.0, lat=12.0, radius=8.0, amp=900.0)]

    # 2 and 3 converge to the same centre at frames 4 and 5, then separate.
    #
    # The separations are wide because DETECTED extent is much larger than the
    # Gaussian sigma: at amp 1000 on a ~373 quiet Sun and a 1.9x threshold, a
    # sigma = 8 deg blob is detected out to ~1.5 sigma = 12 deg radius.  Two
    # such blobs blend into one detection below ~26 deg separation.  If the
    # ground truth said "two objects" while any sane detector saw one, the
    # fixture would be testing nothing.  (That the blend point depends on the
    # threshold at all IS hazard H3; the fixture keeps the designed merge
    # unambiguous so that H3 can be studied deliberately rather than tripped
    # over by accident.)
    sep = [72.0, 60.0, 48.0, 36.0, 0.0, 0.0, 36.0, 48.0][i]
    if sep == 0.0:
        objs.append(dict(gt_id=23, lon=150.0, lat=-10.0, radius=11.0, amp=1200.0))
    else:
        objs.append(dict(gt_id=2, lon=150.0 - sep / 2, lat=-10.0, radius=8.0, amp=1000.0))
        objs.append(dict(gt_id=3, lon=150.0 + sep / 2, lat=-10.0, radius=8.0, amp=1000.0))

    if 2 <= i <= 5:
        objs.append(dict(gt_id=4, lon=280.0, lat=25.0, radius=7.0, amp=850.0))
    return objs


def sub_observer_lons(i: int) -> np.ndarray:
    """Sub-observer Carrington longitudes at frame ``i``.

    They circulate once per Carrington rotation -- which is exactly why the
    m=3 pattern locked to them is dangerous: it rotates in the Carrington
    frame at the period active-longitude studies target.
    """
    days = i * CADENCE_H / 24.0
    drift = 360.0 * days / CARRINGTON_PERIOD_D
    return grid.wrap_lon(SUB_OBSERVER_0 - drift)


def m3_field(i: int) -> np.ndarray:
    """Observer-locked multiplicative efficiency field, 1 +/- M3_AMPLITUDE.

    Minima on the sub-observer longitudes, maxima on the seams between them --
    EUV limb brightening at large emission angle.
    """
    lon = grid.working_lon()[None, :]
    subs = sub_observer_lons(i)
    # Angular distance to the NEAREST sub-observer point, 0..60 deg for 3 obs.
    d = np.min(np.abs(grid.lon_delta(lon[..., None], subs[None, None, :])), axis=-1)
    # Cos profile: minimum at d=0 (under an observer), maximum at d=60 (seam).
    prof = -np.cos(np.radians(d * 3.0))
    field = 1.0 + M3_AMPLITUDE * prof
    return np.broadcast_to(field, (grid.WORKING_NLAT, grid.WORKING_NLON)).copy()


def build() -> tuple[np.ndarray, pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(SEED)
    frames = np.empty((N_FRAMES, grid.WORKING_NLAT, grid.WORKING_NLON), dtype="float32")
    rows = []

    for i in range(N_FRAMES):
        # Intrinsic scene: constant across frames apart from the regions' own
        # evolution.  Degradation is applied to it as a gain, below.
        img = np.full((grid.WORKING_NLAT, grid.WORKING_NLON), QUIET_SUN_0, dtype="float64")

        for o in frame_objects(i):
            img += _blob(o["lon"], o["lat"], o["radius"], o["amp"])
            rows.append(dict(frame=i, **o))

        gain = 1.0 - QUIET_SUN_DECAY * i / (N_FRAMES - 1)
        img *= gain                                      # hazard H2
        img *= m3_field(i)                               # hazard H1
        img += rng.normal(0.0, QUIET_SUN_0 * gain * 0.02, img.shape)  # 2% noise

        if i in (3, 4):                                  # no-coverage wedge
            lon = grid.working_lon()
            img[:, (lon >= 200.0) & (lon < 230.0)] = np.nan

        frames[i] = img

    truth = pd.DataFrame(rows)
    # Lineage ground truth: the merge/split of objects 2 and 3 into 23 and back.
    edges = pd.DataFrame(
        [dict(frame_from=3, id_from=2, frame_to=4, id_to=23, kind="merge"),
         dict(frame_from=3, id_from=3, frame_to=4, id_to=23, kind="merge"),
         dict(frame_from=5, id_from=23, frame_to=6, id_to=2, kind="split"),
         dict(frame_from=5, id_from=23, frame_to=6, id_to=3, kind="split"),
         dict(frame_from=1, id_from=-1, frame_to=2, id_to=4, kind="birth"),
         dict(frame_from=5, id_from=4, frame_to=6, id_to=-1, kind="death")]
    )
    return frames, truth, edges


def times() -> np.ndarray:
    return T0 + np.arange(N_FRAMES) * np.timedelta64(CADENCE_H, "h")


def write(outdir: Path) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    frames, truth, edges = build()

    cube = outdir / "synthetic.zarr"
    if cube.exists():
        import shutil
        shutil.rmtree(cube)
    store.create_cube(cube, times())
    for i in range(N_FRAMES):
        store.write_frame(cube, i, frames[i])

    truth.to_parquet(outdir / "truth_objects.parquet", index=False)
    edges.to_parquet(outdir / "truth_lineage.parquet", index=False)

    digest = hashlib.sha256(np.nan_to_num(frames, nan=-999.0).tobytes()).hexdigest()
    man = {
        "seed": SEED,
        "n_frames": N_FRAMES,
        "shape": list(frames.shape),
        "frames_sha256": digest,
        "quiet_sun_0": QUIET_SUN_0,
        "quiet_sun_decay": QUIET_SUN_DECAY,
        "m3_amplitude": M3_AMPLITUDE,
        "n_truth_rows": int(len(truth)),
        "n_lineage_edges": int(len(edges)),
    }
    MANIFEST.write_text(json.dumps(man, indent=2, sort_keys=True) + "\n")
    write_manifest(outdir / "synthetic.manifest.json",
                   build_manifest(step="W0", outputs=[cube], params=man))
    return man


def check() -> int:
    if not MANIFEST.exists():
        print("no committed manifest; run without --check first", file=sys.stderr)
        return 2
    want = json.loads(MANIFEST.read_text())
    frames, truth, edges = build()
    got = hashlib.sha256(np.nan_to_num(frames, nan=-999.0).tobytes()).hexdigest()
    ok = got == want["frames_sha256"]
    print(f"synthetic fixture sha256 {'OK' if ok else 'MISMATCH'}")
    if not ok:
        print(f"  committed {want['frames_sha256']}\n  regenerated {got}", file=sys.stderr)
    return 0 if ok else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true",
                    help="regenerate and compare against the committed manifest")
    ap.add_argument("--outdir", type=Path, default=FIXTURE_DIR)
    a = ap.parse_args()
    print(resources.budget_line())
    if a.check:
        return check()
    man = write(a.outdir)
    print(json.dumps(man, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
