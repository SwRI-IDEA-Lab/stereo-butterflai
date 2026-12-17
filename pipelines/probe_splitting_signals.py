#!/usr/bin/env python
"""Diagnostic: WHICH SIGNAL could split a blended EUV region?  Arms A, B, C.

**Outside the hashed stage chain, and deliberately so** -- the same standing
as ``probe_fragmentation.py`` and ``measure_clv_by_brightness.py``.  It reads
W4's conditioned cube, W5's label cube and W6's link table, writes four
parquets into ``data/probe_splitting/``, and is **keyed on nothing**: nothing
downstream reads its output, and adding an arm here must not be able to
declare a single detection shard, track or link stale (hard rule 12 read the
other way round, and `_w6b_common` says the same).

THE QUESTION.  46.79% of recovered KMAS group-days share their EUV object
with another group (W6 section 4).  W5 showed the envelope is not one object
with interior structure but two objects flickering -- blended envelopes
merge/split ~2x as often and live 3 nodes against 9.  Before any splitting
rule is pre-registered, this measures **which candidate signal actually
carries the separation information**, on ~3100 real blended pair-epochs whose
answer KMAS already knows.

  Arm A  spatial topology  -- the saddle between the two groups, and how deep
                             each one sits above it.  Threshold-free.
  Arm B  time dependence   -- do the two apertures rise independently?  The
                             PI's hypothesis: flux emergence inside an
                             existing envelope is a localized rise.
  Arm C  kinematic         -- do the two sub-blobs separate?  Two latitudes
                             rotate at different rates.  Immune to H2 and
                             largely to mu, which no photometric signal is.

Arm D (the 195/284 temperature sequence) is ``probe_splitting_channels.py``:
it needs the PNG mirror, and it is gated on reproducing Arm A at 304.

THREE THINGS IT IS NOT.

* **IT IS NOT A TUNING RUN, AND ITS OUTPUT MAY NOT SELECT A RULE.**  KMAS is
  near-side only and the near side rotates in Carrington longitude at exactly
  the Carrington rate -- hazard H1's period.  Choosing a splitting parameter
  by minimising blending would let a near-side, observer-locked statistic
  define the detector, which is what hard rule 8 and PI decision D4 forbid.
  Any rule adopted from this must be pre-registered on its own grounds FIRST,
  with blending reported afterwards as an outcome.
* **It is not evidence that blending is wrong.**  304 A plage is genuinely
  more extended than the sunspot groups inside it; W4's 4.21 : 1 excess sits
  inside the published 2-5x.  Splitting to match KMAS would make the EUV
  catalogue imitate a sunspot catalogue: a scientific choice, not a fix.
* **It publishes no rotation rate.**  Arm C uses only the RELATIVE motion of
  two sub-blobs inside one envelope.  No absolute law enters, nothing imports
  ``track/drift.py`` or ``track/drift_mu.py``, and ``track/rotation.py`` is
  untouched (hard rules 7 and 15).

WHY EVERY SIGNAL COLUMN HAS A CONTROL COLUMN BESIDE IT.  A saddle between two
points 8 deg apart in an extended envelope is mostly a statement about 8 deg,
not about structure.  Four controls are computed in the same sweep, on the
same frames, and **a signal is never reported without its control**:

  1  matched separation and mu, DIFFERENT envelopes -- the primary control,
     and the ceiling: what two genuinely separate regions look like.
  2  group vs a random interior point of its own envelope -- separates
     "structure" from "distance across an extended envelope".
  3  time-shuffled (Arm B) -- permute epochs within a run, preserving each
     aperture's distribution and breaking only the ordering.  The temporal
     analogue of W6's shuffle null, which replaced the misapplied Poisson
     floor (D30).
  4  rotated longitude -- the second point at the same latitude, Carrington
     longitude offset by a fixed amount.

    python pipelines/probe_splitting_signals.py              # all frames
    python pipelines/probe_splitting_signals.py --frames 200 # a fast pass
    python pipelines/probe_splitting_signals.py --arms ac    # skip Arm B
"""

from __future__ import annotations

import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai import grid, resources                          # noqa: E402
from stereo_butterflai.detect import apertures, baseline, topology     # noqa: E402
from stereo_butterflai.io import store                                 # noqa: E402
from stereo_butterflai.provenance import (build_manifest,              # noqa: E402
                                          write_manifest)

from _w3_common import geometry_cube_path, science_frames              # noqa: E402
from _w4_common import condq_cube_path                                 # noqa: E402
from _w5_common import cells_for_cube, label_cube_path                 # noqa: E402
from _w6_common import links_path                                      # noqa: E402
from _w6b_common import (APERTURE_DEG, SEED_MIN_SEP_DEG,               # noqa: E402
                         controls_path, kinematic_path, pairs_path,
                         probe_dir, probe_sets, summary_path, tag_of,
                         temporal_path)

#: The sweep's band.  |lat| <= 70 rather than the whole map: above that the
#: working grid's cells are tiny, the emission is polar-crown filament
#: material rather than active region, and a path through the pole would let
#: two equatorial seeds "connect" over ground that has nothing to do with
#: either of them.
SWEEP_LAT = 70.0

#: Control 4's longitude offset, in degrees.  Fixed, not tuned: 60 deg is far
#: enough that no envelope spans it and near enough that mu is still
#: comparable on the same hemisphere.
ROT_OFFSET_DEG = 60.0

#: Control 1's matching tolerances: same frame, separation within this many
#: degrees and mu within this much.
MATCH_SEP_DEG = 1.5
MATCH_MU = 0.05

#: A pair-run breaks when the two groups are not seen together for longer
#: than this.  Policy-free, and about 1/10 of a rotation: long enough to
#: bridge a missed KMAS observing day, far short of a recurrence.
RUN_GAP_DAYS = 3.0

#: Arm B pads each run by this much on both sides, so a rise that begins
#: before the two groups were first catalogued together is inside the window.
PAD_DAYS = 2.0

#: Persistence levels for ``n_persistent_maxima``, as fractions of the
#: frame's own quiet-Sun level.  Relative, inheriting hard rule 2; the
#: absolute numbers would drift 373 -> 215 DN/s across the series.
PERSIST_LEVELS = (0.05, 0.10, 0.20)

_G: dict = {}


# --------------------------------------------------------------- the plan
def _blended(links: pd.DataFrame, tags: list[str]) -> pd.DataFrame:
    """Recovered links in objects holding two or more DISTINCT groups.

    ``groups_in_object`` is W6's own column and is trusted for the headline
    count, but the pairs are rebuilt here from the rows themselves, because a
    pair needs both uids and the column only carries the count.
    """
    d = links[links.set_tag.isin(tags) & links.recovered.astype(bool)].copy()
    d = d.dropna(subset=["label", "lon", "lat"])
    d["label"] = d["label"].astype(int)
    n = d.groupby(["set_tag", "pos", "label"])["kmas_uid"].transform("nunique")
    return d[n >= 2].copy()


def _pairs_of(rows: list[dict]) -> list[tuple[int, int]]:
    return [(i, j) for i in range(len(rows)) for j in range(i + 1, len(rows))]


def _sep_deg(lon_a, lat_a, lon_b, lat_b) -> float:
    """Great-circle-ish separation, wrap-aware (D12)."""
    dlon = grid.lon_delta(float(lon_a), float(lon_b))
    x = dlon * np.cos(np.deg2rad(0.5 * (float(lat_a) + float(lat_b))))
    return float(np.hypot(x, float(lat_a) - float(lat_b)))


def build_plan(links: pd.DataFrame, sets: list[dict], frames: pd.DataFrame,
               arms: str, drop_pos: set[int]
               ) -> tuple[dict, pd.DataFrame, pd.DataFrame, int]:
    """Everything each frame must compute, worked out before any heavy read.

    Returns ``(per_pos, pair_epochs, runs, n_dropped)``.  ``runs`` is the
    pair-run table Arms B and C are aggregated over; it is built here, from
    the link table alone, so the frame workers never have to know about time.

    ``drop_pos`` carries the one-observer frames out BEFORE the runs are cut,
    not after.  A wedge of longitude on those frames is not observed (D14 as
    NaN, D15 as finite near-zero noise), so a saddle measured across it is a
    saddle in the gap -- and a run that is split by one is a different run
    from a run that is not.
    """
    tags = [s["set_tag"] for s in sets]
    bl = _blended(links, tags)
    n_drop = int(bl.pos.isin(drop_pos).sum())
    bl = bl[~bl.pos.isin(drop_pos)].copy()
    t_of = dict(zip(frames.pos, frames.t_days))

    # ---- the pair-epochs, and the runs they group into
    # Every recovered group on every frame a blended pair sits on.  Control
    # 1 needs these: restricting it to groups that happen to be inside a
    # BLENDED envelope would compare blends against blends and would have
    # been thin as well -- 20 control rows over 12 frames in the first pass.
    allg = (links[links.set_tag.isin(tags) & links.recovered.astype(bool)]
            .dropna(subset=["label", "lon", "lat"]))
    allg = allg[~allg.pos.isin(drop_pos)]

    recs = []
    for (tag, pos, label), g in bl.groupby(["set_tag", "pos", "label"]):
        g = g.drop_duplicates("kmas_uid").sort_values("kmas_uid")
        rows = g.to_dict("records")
        for i, j in _pairs_of(rows):
            a, b = rows[i], rows[j]
            recs.append({
                "set_tag": tag, "pos": int(pos),
                "frame_index": int(a["frame_index"]), "t_obs": a["t_obs"],
                "label": int(label), "uid_a": a["kmas_uid"],
                "uid_b": b["kmas_uid"],
                "lon_a": float(a["lon"]), "lat_a": float(a["lat"]),
                "lon_b": float(b["lon"]), "lat_b": float(b["lat"]),
                "mu_a": float(a["mu_to_winner"]),
                "mu_b": float(b["mu_to_winner"]),
                "groups_in_object": int(a["groups_in_object"]),
                "object_area_deg2": float(a["object_area_deg2"]),
                "track_strict_a": a["track_id_strict"],
                "track_strict_b": b["track_id_strict"],
                "track_dp_a": a["track_id_dominant_parent"],
                "track_dp_b": b["track_id_dominant_parent"],
            })
    pe = pd.DataFrame(recs)
    if pe.empty:
        raise RuntimeError("no blended pair-epochs; the link table is empty "
                           "or the set tags do not match")
    pe["sep_deg"] = [_sep_deg(r.lon_a, r.lat_a, r.lon_b, r.lat_b)
                     for r in pe.itertuples()]
    pe["resolvable"] = pe.sep_deg >= SEED_MIN_SEP_DEG
    pe["t_days"] = pe["pos"].map(t_of)

    # ---- runs: consecutive co-occurrences of the same pair, policy-free
    pe = pe.sort_values(["set_tag", "uid_a", "uid_b", "t_days"])
    key = pe.groupby(["set_tag", "uid_a", "uid_b"])["t_days"]
    newrun = key.diff().fillna(0.0) > RUN_GAP_DAYS
    pe["run"] = newrun.groupby(
        [pe.set_tag, pe.uid_a, pe.uid_b]).cumsum().astype(int)
    pe["run_key"] = (pe.set_tag + "|" + pe.uid_a.astype(str) + "|"
                     + pe.uid_b.astype(str) + "|" + pe.run.astype(str))

    runs = (pe.groupby("run_key")
            .agg(set_tag=("set_tag", "first"), uid_a=("uid_a", "first"),
                 uid_b=("uid_b", "first"), run=("run", "first"),
                 n_epochs=("pos", "nunique"),
                 t_start=("t_days", "min"), t_end=("t_days", "max"),
                 lon_a=("lon_a", "median"), lat_a=("lat_a", "median"),
                 lon_b=("lon_b", "median"), lat_b=("lat_b", "median"),
                 lon_a_ptp=("lon_a", lambda s: float(np.ptp(s))),
                 lon_b_ptp=("lon_b", lambda s: float(np.ptp(s))),
                 sep_deg=("sep_deg", "median"),
                 resolvable=("resolvable", "all"))
            .reset_index())
    runs["duration_days"] = runs.t_end - runs.t_start
    # Does the run sit inside ONE track under each policy?  That is what makes
    # the two policy populations without extracting them twice.
    for pol, ca, cb in (("strict", "track_strict_a", "track_strict_b"),
                        ("dominant_parent", "track_dp_a", "track_dp_b")):
        same = (pe[ca] == pe[cb]).groupby(pe.run_key).all()
        one = (pe.groupby("run_key")[ca].nunique() == 1)
        runs[f"one_track_{pol}"] = (runs.run_key.map(same)
                                    & runs.run_key.map(one)).values

    # ---- what each frame must do
    # Plain dicts, not defaultdicts: these are pickled to the workers, and a
    # defaultdict carrying a lambda is not picklable.
    per_pos: dict[int, dict] = {}
    for r in pe.itertuples():
        j = per_pos.setdefault(int(r.pos), {"objects": {}, "apertures": []})
        o = j["objects"].setdefault(r.set_tag, {}).setdefault(int(r.label), [])
        for uid, lon, lat in ((r.uid_a, r.lon_a, r.lat_a),
                              (r.uid_b, r.lon_b, r.lat_b)):
            if uid not in [x[0] for x in o]:
                o.append((uid, float(lon), float(lat)))

    wanted = set(zip(pe.set_tag, pe.pos))
    for (tag, pos), g in allg.groupby(["set_tag", "pos"]):
        if (tag, int(pos)) not in wanted:
            continue
        j = per_pos.setdefault(int(pos), {"objects": {}, "apertures": []})
        j.setdefault("all_groups", {})[tag] = [
            (r.kmas_uid, int(r.label), float(r.lon), float(r.lat))
            for r in g.drop_duplicates("kmas_uid").itertuples()]

    if "b" in arms:
        all_pos = frames[~frames.pos.isin(drop_pos)].sort_values("t_days")
        tv, pv = all_pos.t_days.values, all_pos.pos.values
        for r in runs.itertuples():
            lo, hi = r.t_start - PAD_DAYS, r.t_end + PAD_DAYS
            sel = pv[(tv >= lo) & (tv <= hi)]
            for p in sel:
                j = per_pos.setdefault(int(p),
                                       {"objects": {}, "apertures": []})
                j["apertures"].append((r.run_key, float(r.lon_a),
                                       float(r.lat_a), float(r.lon_b),
                                       float(r.lat_b)))
    return per_pos, pe, runs, n_drop


# ------------------------------------------------------------- the worker
def _init(cell_index: dict[str, int]):
    _G["contrast"] = store.open_cube(condq_cube_path("parity")).contrast
    _G["mu"] = store.open_cube(geometry_cube_path()).mu
    _G["labels"] = {}
    for tag, (det, ci) in cell_index.items():
        lp = label_cube_path(det, "parity")
        _G["labels"][tag] = (store.open_cube(lp).labels, ci)
    _G["band"] = np.broadcast_to(
        (np.abs(grid.working_lat()) <= SWEEP_LAT)[:, None],
        (grid.WORKING_NLAT, grid.WORKING_NLON)).copy()
    resources.apply_thread_limits(1)


def _ij(lon: float, lat: float) -> tuple[int, int]:
    return int(grid.lat_index(lat)), int(grid.lon_index(lon))


def _ap_max_at(field: np.ndarray, lon: float, lat: float,
               radius_deg: float) -> tuple[float, float, float]:
    """``(value, lon, lat)`` of the brightest pixel within an aperture."""
    m = apertures.aperture_mask(lon, lat, radius_deg) & np.isfinite(field)
    if not m.any():
        return float("nan"), float("nan"), float("nan")
    i, j = np.nonzero(m)
    k = int(np.argmax(field[i, j]))
    return (float(field[i[k], j[k]]), float(grid.working_lon()[j[k]]),
            float(grid.working_lat()[i[k]]))


def _ap_max(field: np.ndarray, lon: float, lat: float) -> float:
    """The brightest pixel within one aperture of a seed.

    The robust stand-in for "this region's core".  A KMAS centroid is a
    sunspot position, not an EUV maximum, and the full-frame sweep finds
    thousands of noise maxima at 0.4 deg/px -- so the maximum over a small
    disc is what a reader means by the region's peak, without inheriting
    either error.
    """
    m = apertures.aperture_mask(lon, lat, APERTURE_DEG) & np.isfinite(field)
    return float(np.max(field[m])) if m.any() else float("nan")


def _pct_fn(field: np.ndarray, band: np.ndarray):
    """A within-frame percentile, computed once per frame.

    The only form of a depth that transfers to Arm D: a byte-scaled 8-bit PNG
    preserves the ORDER of intensities and nothing about their spacing, so a
    depth in field units is incomparable across channels and a percentile is
    exactly comparable (``io/png_map.py``, ``topology.percentile_of``).
    """
    v = np.sort(field[band][np.isfinite(field[band])])
    n = v.size

    def pct(x: float) -> float:
        if n == 0 or not np.isfinite(x):
            return float("nan")
        return float(100.0 * np.searchsorted(v, x, side="right") / n)
    return pct


def work(pos: int, job: dict, frame_index: int, rng_seed: int) -> dict:
    field = _G["contrast"].isel(time=frame_index).values.astype(float)
    mu = _G["mu"].isel(time=frame_index).values.astype(float)
    band = _G["band"]
    quiet = baseline.threshold_level(field, 1.0, reference=None)
    pct = _pct_fn(field, band)
    rng = np.random.default_rng(rng_seed)

    # ---- the seed list: real groups, plus controls 2 and 4
    seeds: list[tuple[int, int]] = []
    sid: dict[tuple, int] = {}

    def add(key, lon, lat) -> int:
        if key in sid:
            return sid[key]
        sid[key] = len(seeds)
        seeds.append(_ij(lon, lat))
        return sid[key]

    labmaps = {}
    for tag, rows in job.get("all_groups", {}).items():
        for uid, label, lon, lat in rows:
            add(("g", tag, int(label), uid), lon, lat)
    for tag, objs in job["objects"].items():
        arr, ci = _G["labels"][tag]
        labmaps[tag] = arr.isel(time=pos, cell=ci).values
        for label, members in objs.items():
            foot = labmaps[tag] == int(label)
            if not foot.any():
                continue                              # D27: empty label
            fi, fj = np.nonzero(foot)
            for uid, lon, lat in members:
                add(("g", tag, label, uid), lon, lat)
                # control 2: a random interior point of this envelope
                k = int(rng.integers(fi.size))
                key = ("r", tag, label, uid)
                sid[key] = len(seeds)
                seeds.append((int(fi[k]), int(fj[k])))
                # control 4: same latitude, longitude rotated by a fixed
                # amount.  Not necessarily on any object, which is the point.
                add(("x", tag, label, uid), grid.wrap_lon(lon
                                                          + ROT_OFFSET_DEG),
                    lat)

    # Arm B FIRST, and unconditionally.  Most frames in a run's padded
    # window carry no blended object of their own, and returning early on
    # an empty seed list dropped their apertures: 5 epochs present against 9
    # expected, which is a truncated rise and reads exactly like no rise.
    apers_only = []
    for run_key, lon_a, lat_a, lon_b, lat_b in job["apertures"]:
        apers_only.append({
            "run_key": run_key, "pos": pos, "frame_index": frame_index,
            "quiet_level": quiet,
            "y_a": apertures.aperture_stat(field, lon_a, lat_a,
                                           radius_deg=APERTURE_DEG),
            "y_b": apertures.aperture_stat(field, lon_b, lat_b,
                                           radius_deg=APERTURE_DEG),
            "mu_a": float(mu[_ij(lon_a, lat_a)]),
            "mu_b": float(mu[_ij(lon_b, lat_b)]),
        })
    if not seeds:
        return {"spatial": [], "controls": [], "apertures": apers_only}
    sweep = topology.analyse(field, band, seeds)
    n_max = len(sweep.maxima)

    def stats(ka, kb, lon_a, lat_a, lon_b, lat_b, prefix="") -> dict:
        ia, ib = sid[ka], sid[kb]
        p = sweep.pair(ia, ib, field)
        va = float(field[seeds[ia]])
        vb = float(field[seeds[ib]])
        bot = p["bottleneck_seed"]
        apa, apb = _ap_max(field, lon_a, lat_a), _ap_max(field, lon_b, lat_b)
        out = {
            f"{prefix}bottleneck_seed": bot,
            f"{prefix}bottleneck_pct": pct(bot),
            f"{prefix}value_a": va, f"{prefix}value_b": vb,
            f"{prefix}persistence_seed": min(va, vb) - bot,
            f"{prefix}apmax_a": apa, f"{prefix}apmax_b": apb,
            f"{prefix}depth_aperture": min(apa, apb) - bot,
            f"{prefix}depth_aperture_quiet": (min(apa, apb) - bot) / quiet,
            f"{prefix}depth_aperture_pct": pct(min(apa, apb)) - pct(bot),
            f"{prefix}bottleneck_peak": p["bottleneck_peak"],
            f"{prefix}persistence_peak": p["persistence"],
            f"{prefix}same_peak": p["same_peak"],
            # The DEPLOYABLE form of the depth, added for the splitting
            # pre-registration's transfer check (docs/plans/splitting_rule.md
            # section 5).  depth_aperture_pct is measured between two
            # APERTURES placed at sunspot-group positions; a rule applied on
            # the far side has no such positions and must work between the
            # object's OWN maxima.  The two are not the same statistic and
            # the gap is measured rather than assumed.  Purely additive: no
            # column above changes.
            # `peak_*_value` is always PRESENT and may be NaN (topology.pair
            # writes NaN, never None), so these guard on finiteness, not on
            # `is not None` -- which would always pass and quietly compare
            # against NaN.
            f"{prefix}peak_a_value": p["peak_a_value"],
            f"{prefix}peak_b_value": p["peak_b_value"],
            f"{prefix}depth_peak_pct": (
                pct(min(p["peak_a_value"], p["peak_b_value"]))
                - pct(p["bottleneck_peak"])
                if np.isfinite(p["bottleneck_peak"])
                and np.isfinite(p["peak_a_value"])
                and np.isfinite(p["peak_b_value"]) else float("nan")),
            # Does the aperture maximum coincide with the peak the seed's
            # basin belongs to?  If it does not, the calibrated statistic is
            # not measuring the structure the deployed rule would act on.
            f"{prefix}apmax_is_peak_a": bool(
                np.isfinite(p["peak_a_value"])
                and abs(apa - p["peak_a_value"]) <= 1e-9),
            f"{prefix}apmax_is_peak_b": bool(
                np.isfinite(p["peak_b_value"])
                and abs(apb - p["peak_b_value"]) <= 1e-9),
        }
        return out

    spatial, controls = [], []

    # ---- Arm A, and controls 2 and 4, pair by pair
    for tag, objs in job["objects"].items():
        for label, members in objs.items():
            if ("g", tag, label, members[0][0]) not in sid:
                continue
            foot = labmaps[tag] == int(label)
            # n_persistent_maxima: measured INSIDE the footprint, where the
            # persistence filter is exactly what removes the noise maxima the
            # full-frame sweep is full of.
            osw = topology.analyse(field, foot, [])
            pers = np.array([m["persistence"] for m in osw.maxima
                             if np.isfinite(m["persistence"])])
            nmax = {f"n_max_p{int(100 * h):02d}": int(np.sum(pers >= h * quiet))
                    for h in PERSIST_LEVELS}
            nmax["n_max_total"] = len(osw.maxima)
            for i, j in _pairs_of(members):
                ua, la_, lb_ = members[i][0], members[i], members[j]
                row = {"set_tag": tag, "pos": pos, "frame_index": frame_index,
                       "label": int(label), "uid_a": ua, "uid_b": lb_[0],
                       "quiet_level": quiet, "n_maxima_frame": n_max,
                       "mu_a": float(mu[_ij(la_[1], la_[2])]),
                       "mu_b": float(mu[_ij(lb_[1], lb_[2])]),
                       "sep_deg": _sep_deg(la_[1], la_[2], lb_[1], lb_[2])}
                row.update(nmax)
                row.update(stats(("g", tag, label, la_[0]),
                                 ("g", tag, label, lb_[0]),
                                 la_[1], la_[2], lb_[1], lb_[2]))
                # The EUV core nearest each group, for Arm C.  TETHERED to
                # the KMAS seed by construction -- it is the brightest pixel
                # within 2 aperture radii of it -- so it is NOT an
                # independent, far-side-deployable sub-blob position, and
                # Arm C says so in its own words.
                for who, (uid, lon, lat) in (("a", la_), ("b", lb_)):
                    v, pl, pb = _ap_max_at(field, lon, lat, 2 * APERTURE_DEG)
                    row[f"core_{who}_value"] = v
                    row[f"core_{who}_lon"] = pl
                    row[f"core_{who}_lat"] = pb
                # object-restricted bottleneck, to show the full-frame sweep
                # gives the same answer for two seeds in one footprint
                osw2 = topology.analyse(field, foot,
                                        [_ij(la_[1], la_[2]),
                                         _ij(lb_[1], lb_[2])])
                row["bottleneck_in_object"] = osw2.bottleneck.get(
                    (0, 1), float("nan"))
                spatial.append(row)

                # control 2, both ways round: group vs a random interior point
                for who, (uid, lon, lat) in (("a", la_), ("b", lb_)):
                    c = {"set_tag": tag, "pos": pos, "label": int(label),
                         "uid_a": uid, "uid_b": f"RANDOM_{who}",
                         "control": "random_interior", "quiet_level": quiet,
                         "sep_deg": _sep_deg(
                             lon, lat,
                             grid.working_lon()[seeds[sid[("r", tag, label,
                                                           uid)]][1]],
                             grid.working_lat()[seeds[sid[("r", tag, label,
                                                           uid)]][0]])}
                    rp = seeds[sid[("r", tag, label, uid)]]
                    c.update(stats(("g", tag, label, uid),
                                   ("r", tag, label, uid), lon, lat,
                                   float(grid.working_lon()[rp[1]]),
                                   float(grid.working_lat()[rp[0]])))
                    controls.append(c)
                    # control 4: rotated longitude
                    rl = grid.wrap_lon(lon + ROT_OFFSET_DEG)
                    c4 = {"set_tag": tag, "pos": pos, "label": int(label),
                          "uid_a": uid, "uid_b": f"ROT_{who}",
                          "control": "rotated_longitude",
                          "quiet_level": quiet, "sep_deg": float("nan")}
                    c4.update(stats(("g", tag, label, uid),
                                    ("x", tag, label, uid), lon, lat, rl, lat))
                    controls.append(c4)

    # ---- control 1: DIFFERENT envelopes, over every recovered group on the
    # frame.  Matched on separation and mu at the summary step, where the
    # tolerances are visible beside the numbers they produced.
    for tag, rows in job.get("all_groups", {}).items():
        allg = [(int(label), uid, lon, lat) for uid, label, lon, lat in rows
                if ("g", tag, int(label), uid) in sid]
        for i in range(len(allg)):
            for j in range(i + 1, len(allg)):
                if allg[i][0] == allg[j][0]:
                    continue                          # same envelope: signal
                la_, lb_ = allg[i], allg[j]
                c = {"set_tag": tag, "pos": pos, "label": -1,
                     "uid_a": la_[1], "uid_b": lb_[1],
                     "control": "different_envelope", "quiet_level": quiet,
                     "sep_deg": _sep_deg(la_[2], la_[3], lb_[2], lb_[3]),
                     "mu_a": float(mu[_ij(la_[2], la_[3])]),
                     "mu_b": float(mu[_ij(lb_[2], lb_[3])])}
                c.update(stats(("g", tag, la_[0], la_[1]),
                               ("g", tag, lb_[0], lb_[1]),
                               la_[2], la_[3], lb_[2], lb_[3]))
                controls.append(c)

    return {"spatial": spatial, "controls": controls,
            "apertures": apers_only}


def _run_chunk(args):
    pos_list, jobs, fidx, cell_index, seed0 = args
    if "contrast" not in _G:
        _init(cell_index)
    out = {"spatial": [], "controls": [], "apertures": []}
    for p in pos_list:
        r = work(int(p), jobs[p], int(fidx[p]), seed0 + int(p))
        for k in out:
            out[k].extend(r[k])
    return out


# ------------------------------------------------------- Arms B and C
def arm_b(ap: pd.DataFrame, runs: pd.DataFrame, frames: pd.DataFrame,
          drop_pos: set[int] = frozenset(), n_shuffle: int = 200,
          seed: int = 20261216) -> pd.DataFrame:
    """Per run: do the two apertures rise independently?

    Every statistic is computed on the **mu-regressed** series, and the raw
    version is kept beside it so a reader can see what the conditioning did.
    The common mode is reported as its own amplitude and NOT removed before
    correlating: with two apertures its residuals are equal and opposite by
    construction, and their correlation is -1 whatever the data say.  **The mu trap, stated up front**: intensity growth
    is partly a region rotating toward disc centre, the conditioned field
    removes only the MEAN CLV, and D20 says the CLV is brightness-dependent
    and W3b fixed that only partially -- weakest exactly over AR cores.  The
    mu-correlation of each statistic is a column, not a footnote.
    """
    t_of = dict(zip(frames.pos, frames.t_days))
    # The denominator is the frames that COULD have been sampled: a
    # one-observer frame is not a missing measurement, it is a frame this
    # probe refuses (D14 / D15), and counting it as missing would mark every
    # window incomplete.
    fr = frames[~frames.pos.isin(drop_pos)]
    ap = ap.copy()
    ap["t_days"] = ap["pos"].map(t_of)
    rng = np.random.default_rng(seed)
    meta = runs.set_index("run_key")
    rows = []
    for run_key, g in ap.groupby("run_key"):
        g = g.sort_values("t_days")
        m = meta.loc[run_key]
        t = g.t_days.values
        ya, yb = g.y_a.values, g.y_b.values
        mua, mub = g.mu_a.values, g.mu_b.values
        n_exp = int(np.sum((fr.t_days >= m.t_start - PAD_DAYS)
                           & (fr.t_days <= m.t_end + PAD_DAYS)))
        ok = np.isfinite(ya) & np.isfinite(yb)
        row = {"run_key": run_key, "set_tag": m.set_tag, "uid_a": m.uid_a,
               "uid_b": m.uid_b, "run": int(m.run),
               "n_epochs_present": int(ok.sum()), "n_epochs_expected": n_exp,
               "window_complete": bool(ok.sum() >= n_exp),
               "n_co_epochs": int(m.n_epochs),
               "duration_days": float(m.duration_days),
               "sep_deg": float(m.sep_deg), "resolvable": bool(m.resolvable),
               "one_track_strict": bool(m.one_track_strict),
               "one_track_dominant_parent": bool(m.one_track_dominant_parent),
               "mu_median_a": float(np.nanmedian(mua)),
               "mu_median_b": float(np.nanmedian(mub))}
        row.update({f"raw_{k}": v
                    for k, v in apertures.decorrelation(ya, yb).items()})
        ra = apertures.regress_out(ya, mua)
        rb = apertures.regress_out(yb, mub)
        row.update({f"mures_{k}": v
                    for k, v in apertures.decorrelation(ra, rb).items()})
        # THE COMMON MODE IS REPORTED, ITS RESIDUAL CORRELATION IS NOT.
        # With exactly two apertures the across-aperture median IS their
        # mean, so the two residuals are equal and opposite and their
        # Spearman coefficient is -1.0000 for every run, whatever the data
        # say.  The first pass printed that median: a column that cannot
        # change is not a measurement (D26's shape), so it is absent here
        # and the shuffle null runs on the mu-regressed series instead.
        row["common_mode_sd"] = float(np.nanstd(np.nanmedian(
            np.vstack([ra, rb]), axis=0)))
        # growth asynchrony, on the mu-regressed series (NOT the common-mode
        # residual: subtracting the common mode would create an antiphase rise
        # out of a shared one, which is precisely the artefact to avoid)
        ga = apertures.growth_metrics(t, ra)
        gb = apertures.growth_metrics(t, rb)
        for k in ("t_peak", "t_half", "t_min", "rise_rate", "peak_value"):
            row[f"a_{k}"], row[f"b_{k}"] = ga[k], gb[k]
        row["lag_peak_days"] = ga["t_peak"] - gb["t_peak"]
        row["lag_half_days"] = ga["t_half"] - gb["t_half"]
        row["transient_frac_a"] = apertures.transient_fraction(ra)
        row["transient_frac_b"] = apertures.transient_fraction(rb)
        # the mu-correlation of the series itself: the H1 check
        row["mu_corr_a"] = apertures.decorrelation(ya, mua)["rho"]
        row["mu_corr_b"] = apertures.decorrelation(yb, mub)["rho"]
        # CONTROL 3: shuffle the epochs within each aperture.  Preserves each
        # aperture's distribution exactly and breaks only the ordering.
        if ok.sum() >= 4:
            sh = []
            for _ in range(n_shuffle):
                pa = rng.permutation(ra[ok])
                pb = rng.permutation(rb[ok])
                sh.append(apertures.decorrelation(pa, pb)["rho"])
            sh = np.array(sh, dtype=float)
            row["shuffle_rho_mean"] = float(np.nanmean(sh))
            row["shuffle_rho_sd"] = float(np.nanstd(sh))
            r = row["mures_rho"]
            row["shuffle_z"] = ((r - np.nanmean(sh)) / np.nanstd(sh)
                                if np.isfinite(r) and np.nanstd(sh) > 0
                                else np.nan)
        else:
            row["shuffle_rho_mean"] = row["shuffle_rho_sd"] = np.nan
            row["shuffle_z"] = np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def arm_c(sp: pd.DataFrame, pe: pd.DataFrame, runs: pd.DataFrame
          ) -> pd.DataFrame:
    """Per run: do the two sub-structures separate?

    RELATIVE motion only.  No absolute rotation law enters and none is
    published: a slope here is the difference between two sub-structures of
    one envelope, which is exactly the quantity that is invariant to whatever
    law the Sun actually obeys (hard rules 7 and 15).  Nothing here imports
    ``track/drift.py`` or ``track/drift_mu.py``, and ``track/rotation.py`` is
    untouched.

    TWO COLUMNS, AND ONLY ONE OF THEM IS EUV.

    ``kmas_*`` is the relative motion of the two SUNSPOT GROUP positions: a
    free external check, near-side only, and not deployable on the far side.

    ``core_*`` is the relative motion of the two EUV cores -- but each core
    is the brightest pixel within 2 deg of its own KMAS seed, so it is
    **tethered to the sunspot position and is not independent of it**.  It
    says whether the EUV follows the sunspot separation, which is worth
    knowing; it is NOT the far-side-deployable measurement, and this probe
    does not make that measurement.  A sub-blob position good enough for the
    far side needs sub-blob IDENTITY across epochs, which is a tracker, not
    a column, and would be a pre-registration.

    THE SIGNAL IS THE SPREAD, NOT THE MEAN.  A pair whose separation rate is
    indistinguishable from zero carries no kinematic information however long
    it is observed, so ``sep_rate`` is reported beside ``sep_rate_sd`` -- the
    straight-line residual scatter -- and a rate smaller than its own scatter
    means nothing.
    """
    def slope(t, y):
        ok = np.isfinite(t) & np.isfinite(y)
        if ok.sum() < 3 or np.ptp(t[ok]) <= 0:
            return np.nan, np.nan
        c = np.polyfit(t[ok], y[ok], 1)
        res = y[ok] - np.polyval(c, t[ok])
        return float(c[0]), float(np.std(res))

    key = ["set_tag", "pos", "label", "uid_a", "uid_b"]
    cols = [c for c in ("core_a_lon", "core_a_lat", "core_b_lon",
                        "core_b_lat") if c in sp.columns]
    d = pe.merge(sp[key + cols].drop_duplicates(key), on=key, how="left")
    meta = runs.set_index("run_key")
    rows = []
    for run_key, g in d.groupby("run_key"):
        g = g.sort_values("t_days")
        t = g.t_days.values
        m = meta.loc[run_key]
        lat_mid = np.deg2rad(0.5 * (g.lat_a.values + g.lat_b.values))
        dlon_k = grid.lon_delta(g.lon_a.values, g.lon_b.values)
        dlat_k = g.lat_a.values - g.lat_b.values
        sep_k = np.hypot(dlon_k * np.cos(lat_mid), dlat_k)
        r_lon, _ = slope(t, dlon_k)
        r_lat, _ = slope(t, dlat_k)
        r_sep, sd_sep = slope(t, sep_k)
        row = {
            "run_key": run_key, "set_tag": m.set_tag, "uid_a": m.uid_a,
            "uid_b": m.uid_b, "n_epochs": int(m.n_epochs),
            "duration_days": float(m.duration_days),
            "sep_deg": float(m.sep_deg), "resolvable": bool(m.resolvable),
            "dlat_deg": float(np.nanmedian(np.abs(dlat_k))),
            "kmas_dlon_rate": r_lon, "kmas_dlat_rate": r_lat,
            "kmas_sep_rate": r_sep, "kmas_sep_rate_sd": sd_sep,
            "kmas_sep_ptp": (float(np.ptp(sep_k[np.isfinite(sep_k)]))
                             if np.isfinite(sep_k).any() else np.nan),
        }
        if cols:
            dlon_c = grid.lon_delta(g.core_a_lon.values, g.core_b_lon.values)
            dlat_c = g.core_a_lat.values - g.core_b_lat.values
            sep_c = np.hypot(dlon_c * np.cos(lat_mid), dlat_c)
            cr, csd = slope(t, sep_c)
            row["core_sep_rate"] = cr
            row["core_sep_rate_sd"] = csd
            row["core_n_measured"] = int(np.isfinite(sep_c).sum())
        rows.append(row)
    return pd.DataFrame(rows)


STAT_COLS = ("bottleneck_seed", "bottleneck_pct", "persistence_seed",
             "depth_aperture", "depth_aperture_quiet", "depth_aperture_pct",
             "persistence_peak")


def _auc(a: np.ndarray, b: np.ndarray) -> float:
    """P(signal < control), ties counted as half.  0.5 is no information."""
    return float(np.mean(a < b) + 0.5 * np.mean(a == b))


def summarise(sp: pd.DataFrame, ct: pd.DataFrame) -> pd.DataFrame:
    """Every Arm A statistic beside its MATCHED control, or not at all.

    THE SEPARATIONS BARELY OVERLAP, AND THAT IS THE FIRST RESULT HERE.  A
    co-envelope pair is by construction inside one footprint and a
    different-envelope pair is by construction not, so the two separation
    distributions sit in different places -- medians near 13 deg and 53 deg
    in the first pass.  Matching on separation therefore throws most of both
    away, and the n that survives is quoted beside every number.  A reader
    who skips it is reading a comparison of 8 deg with 50 deg and calling it
    structure.

    Two matched comparisons, both reported:

    ``same_frame``  the control is on the SAME frame as the signal, so the
                    activity level, the quiet-Sun level and the observer
                    geometry are identical by construction -- which no
                    after-the-fact covariate adjustment can promise.  Few.
    ``pooled``      the control is any frame of the same track set.  Many,
                    and the per-frame confounds are back.

    Controls 2 and 4 need no matching: they are the same group on the same
    frame at a chosen separation, so they are matched by construction.

    The effect size is the AUC: the probability that a co-envelope pair is
    SHALLOWER than its matched control.  It is a description of a measured
    difference and **not a threshold**.  No cut is taken here and none may
    be taken from here (hard rule 8, decision D4).
    """
    if sp.empty or ct.empty:
        return pd.DataFrame()
    rows = []
    rng = np.random.default_rng(20261216)
    cols = [c for c in STAT_COLS if c in sp.columns]

    # ---- controls 2 and 4: matched by construction, joined on the group
    for name in ("random_interior", "rotated_longitude"):
        c = ct[ct.control == name]
        if c.empty:
            continue
        c = c.assign(_g=c.uid_a.astype(str) + "|" + c.pos.astype(str)
                     + "|" + c.set_tag)
        c = c.drop_duplicates("_g").set_index("_g")
        for tag, g in sp.groupby("set_tag"):
            left, right = [], []
            for r in g.itertuples():
                for uid in (r.uid_a, r.uid_b):
                    k = f"{uid}|{r.pos}|{tag}"
                    if k in c.index:
                        left.append(r.Index)
                        right.append(k)
            if len(left) < 10:
                continue
            S, C = sp.loc[left], c.loc[right]
            for col in cols:
                if col not in C:
                    continue
                x, y = S[col].values.astype(float), C[col].values.astype(float)
                m = np.isfinite(x) & np.isfinite(y)
                if m.sum() < 10:
                    continue
                rows.append({"set_tag": tag, "arm": "A", "statistic": col,
                             "control": name, "matching": "by_construction",
                             "n_matched": int(m.sum()),
                             "signal_median": float(np.median(x[m])),
                             "control_median": float(np.median(y[m])),
                             "auc_signal_shallower": _auc(x[m], y[m])})

    # ---- control 1: matched on separation and mu
    de = ct[ct.control == "different_envelope"]
    for tag, g in sp.groupby("set_tag"):
        d = de[de.set_tag == tag]
        if d.empty or g.empty:
            continue
        dsep = d.sep_deg.values.astype(float)
        dmu = 0.5 * (d.mu_a.values + d.mu_b.values)
        dpos = d.pos.values
        for mode in ("same_frame", "pooled"):
            left, right = [], []
            for r in g.itertuples():
                mus = 0.5 * (r.mu_a + r.mu_b)
                ok = ((np.abs(dsep - r.sep_deg) <= MATCH_SEP_DEG)
                      & (np.abs(dmu - mus) <= MATCH_MU))
                if mode == "same_frame":
                    ok &= dpos == r.pos
                w = np.flatnonzero(ok)
                if not w.size:
                    continue
                left.append(r.Index)
                right.append(d.index[w[int(rng.integers(w.size))]])
            if len(left) < 10:
                rows.append({"set_tag": tag, "arm": "A",
                             "statistic": "(none reportable)",
                             "control": "different_envelope",
                             "matching": mode, "n_matched": len(left),
                             "signal_median": np.nan,
                             "control_median": np.nan,
                             "auc_signal_shallower": np.nan})
                continue
            S, C = sp.loc[left], de.loc[right]
            for col in cols:
                if col not in C:
                    continue
                x, y = S[col].values.astype(float), C[col].values.astype(float)
                m = np.isfinite(x) & np.isfinite(y)
                if m.sum() < 10:
                    continue
                rows.append({"set_tag": tag, "arm": "A", "statistic": col,
                             "control": "different_envelope",
                             "matching": mode, "n_matched": int(m.sum()),
                             "signal_median": float(np.median(x[m])),
                             "control_median": float(np.median(y[m])),
                             "auc_signal_shallower": _auc(x[m], y[m]),
                             "match_sep_deg": MATCH_SEP_DEG,
                             "match_mu": MATCH_MU})
    out = pd.DataFrame(rows)
    if len(out):
        out["signal_sep_median"] = float(np.nanmedian(sp.sep_deg))
        out["control_sep_median"] = float(np.nanmedian(de.sep_deg)) \
            if len(de) else np.nan
    return out


def report_arm_b(b: pd.DataFrame, min_epochs: int = 6) -> None:
    """Arm B, each statistic beside control 3 and beside its own mu check.

    ``min_epochs`` is a REPORTING floor, not a selection: a Spearman
    coefficient from four epochs and one from forty are not the same
    measurement (the rule W6's ``recall_by`` follows), and the excluded runs
    are counted rather than dropped quietly.  Truncated windows are counted
    too: a rise cut off at the window edge looks exactly like no rise.
    """
    print("\nArm B -- time dependence.  Control 3 is the within-run epoch "
          "shuffle.")
    print(f"  {len(b)} runs; {int((b.n_epochs_present >= min_epochs).sum())} "
          f"with >= {min_epochs} epochs; "
          f"{int(b.window_complete.sum())} windows complete "
          f"({int((~b.window_complete).sum())} truncated and EXCLUDED from "
          "the growth statistics).\n  On the 12-h FITS arm completeness is "
          "near-automatic -- the mirror covers the whole window -- and the "
          "flag\n  earns its keep on the PNG arm, where phase 2 is still "
          "loading while phase 1 is analysed.")
    for tag, g in b.groupby("set_tag"):
        g = g[(g.n_epochs_present >= min_epochs) & g.window_complete]
        if not len(g):
            print(f"  {tag}: no complete window with >= {min_epochs} epochs")
            continue
        print(f"  {tag}  n = {len(g)}  "
              f"(one track: strict {int(g.one_track_strict.sum())}, "
              f"dominant_parent "
              f"{int(g.one_track_dominant_parent.sum())})")
        for col, what in (("raw_rho", "aperture correlation, raw"),
                          ("mures_rho", "aperture correlation, mu-regressed"),
                          ("shuffle_rho_mean", "  CONTROL 3 shuffled"),
                          ("shuffle_z", "  signal vs shuffle, sigma"),
                          ("mu_corr_a", "mu correlation, aperture a"),
                          ("mu_corr_b", "mu correlation, aperture b"),
                          ("lag_peak_days", "peak lag, days"),
                          ("lag_half_days", "half-rise lag, days"),
                          ("transient_frac_a", "single-frame excursions, a"),
                          ("transient_frac_b", "single-frame excursions, b"),
                          ("common_mode_sd", "common-mode amplitude")):
            v = g[col].astype(float).values
            ok = np.isfinite(v)
            if ok.sum() < 5:
                continue
            print(f"    {what:<38} median {np.median(v[ok]):8.4f}  "
                  f"[{np.percentile(v[ok], 25):7.4f}, "
                  f"{np.percentile(v[ok], 75):7.4f}]  n {int(ok.sum())}")
    print("    NOTE: a two-aperture common-mode residual correlation is "
          "-1 by construction and is NOT reported.")


def report_arm_c(c: pd.DataFrame, min_epochs: int = 4) -> None:
    """Arm C, with its own scatter as the control: a rate below it is nothing.

    There is no external control here and none is invented.  The comparison
    a kinematic signal has to beat is its OWN straight-line residual
    scatter, and the fraction of runs clearing it is the headline.
    """
    print("\nArm C -- differential motion.  RELATIVE rates only; no rotation "
          "law enters and none is published (hard rules 7, 15).")
    for tag, g in c.groupby("set_tag"):
        g = g[g.n_epochs >= min_epochs]
        if not len(g):
            continue
        r = (g.kmas_sep_rate.abs() / g.kmas_sep_rate_sd).values
        print(f"  {tag}  n = {len(g)} runs with >= {min_epochs} epochs, "
              f"median span {g.duration_days.median():.1f} d")
        for col, what in (("sep_deg", "separation, deg"),
                          ("kmas_sep_rate", "KMAS separation rate, deg/day"),
                          ("kmas_sep_rate_sd", "  its own residual scatter"),
                          ("core_sep_rate",
                           "EUV core rate (TETHERED to KMAS)"),
                          ("core_sep_rate_sd", "  its own residual scatter")):
            if col not in g:
                continue
            v = g[col].astype(float).values
            ok = np.isfinite(v)
            if ok.sum() < 5:
                continue
            print(f"    {what:<38} median {np.median(v[ok]):8.4f}  "
                  f"[{np.percentile(v[ok], 25):7.4f}, "
                  f"{np.percentile(v[ok], 75):7.4f}]  n {int(ok.sum())}")
        print(f"    {'|rate| exceeding its own scatter':<38} "
              f"{float(np.nanmean(r > 1)):8.4f}")
    print("    NOTE: the EUV core is the brightest pixel within 2 deg of its "
          "KMAS seed.\n          It is NOT independent of the sunspot "
          "position and NOT far-side deployable.")


# ------------------------------------------------------------------- main
def main() -> int:
    ap_ = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap_.add_argument("--frames", type=int, default=0,
                     help="cap the number of blended frames (0 = all)")
    ap_.add_argument("--arms", default="abc",
                     help="which arms to run, letters from 'abc'")
    ap_.add_argument("--workers", type=int, default=0)
    a = ap_.parse_args()
    arms = a.arms.lower()
    t0 = time.time()

    resources.apply_thread_limits(1)
    sets = [dict(t, set_tag=tag_of(t)) for t in probe_sets()]
    print("probe sets:")
    for s in sets:
        print(f"  {s['arm']:<11} {s['set_tag']}")
    cell_index = {
        s["set_tag"]: (s["detector"],
                       cells_for_cube(s["detector"]).index(
                           (float(s["rung"]), float(s["min_area_deg2"]))))
        for s in sets}

    sci = science_frames().reset_index(drop=True)
    frames = pd.DataFrame({
        "pos": np.arange(len(sci)), "frame_index": sci.frame_index.values,
        "t_days": (sci.t_obs - sci.t_obs.min()).dt.total_seconds() / 86400.0,
        "one_observer": sci.one_observer.values})
    links = pd.read_parquet(links_path())
    bad = set(int(p) for p in frames.pos[frames.one_observer.astype(bool)])
    jobs, pe, runs, dropped = build_plan(links, sets, frames, arms, bad)

    order = sorted(jobs)
    if a.frames:
        order = order[::max(1, len(order) // a.frames)][:a.frames]
        jobs = {p: jobs[p] for p in order}
    fidx = dict(zip(frames.pos, frames.frame_index))

    print(f"\n{len(pe)} blended pair-epochs, {len(runs)} pair-runs, "
          f"{len(order)} frames to sweep "
          f"({dropped} pair-epochs dropped as one-observer: D14/D15)")
    print(f"  arms = {arms}; aperture {APERTURE_DEG} deg; "
          f"sweep band |lat| <= {SWEEP_LAT:g}")

    nw = resources.worker_count(a.workers or None)
    chunks = [list(c) for c in np.array_split(np.array(order),
                                              max(1, min(nw * 4, len(order))))]
    payload = [(c, {p: jobs[p] for p in c}, fidx, cell_index, 1000)
               for c in chunks if len(c)]
    out = {"spatial": [], "controls": [], "apertures": []}
    print(f"  {nw} workers, {len(payload)} chunks")
    with ProcessPoolExecutor(max_workers=nw) as ex:
        for i, r in enumerate(ex.map(_run_chunk, payload), start=1):
            for k in out:
                out[k].extend(r[k])
            if i % 10 == 0 or i == len(payload):
                print(f"    {i}/{len(payload)} chunks  "
                      f"{time.time() - t0:7.1f}s", flush=True)

    sp = pd.DataFrame(out["spatial"])
    ct = pd.DataFrame(out["controls"])
    probe_dir()
    sp.to_parquet(pairs_path(), index=False)
    ct.to_parquet(controls_path(), index=False)
    print(f"\nArm A   {len(sp)} pair-epoch rows   -> {pairs_path()}")
    print(f"controls {len(ct)} rows "
          f"({ct.control.value_counts().to_dict() if len(ct) else {}})"
          f"  -> {controls_path()}")

    if len(sp):
        agree = sp.dropna(subset=["bottleneck_seed", "bottleneck_in_object"])
        if len(agree):
            d = np.abs(agree.bottleneck_seed - agree.bottleneck_in_object)
            print(f"  full-frame vs object-restricted bottleneck: "
                  f"worst |diff| {d.max():.3e} over {len(agree)} pairs "
                  f"({float(np.mean(d < 1e-12)):.4f} exact)")

    kin = None
    if "c" in arms and len(sp):
        kin = arm_c(sp, pe, runs)
        kin.to_parquet(kinematic_path(), index=False)
        print(f"Arm C   {len(kin)} pair-run rows    -> {kinematic_path()}")

    tmp = None
    if "b" in arms and out["apertures"]:
        apdf = pd.DataFrame(out["apertures"])
        tmp = arm_b(apdf, runs, frames, bad)
        tmp.to_parquet(temporal_path(), index=False)
        print(f"Arm B   {len(tmp)} pair-run rows    -> {temporal_path()}")

    summ = summarise(sp, ct)
    if len(summ):
        summ.to_parquet(summary_path(), index=False)
        print(f"\nArm A, EVERY statistic beside its control "
              f"(match |dsep| <= {MATCH_SEP_DEG} deg, |dmu| <= {MATCH_MU})")
        print(f"  separation medians: signal "
              f"{summ.signal_sep_median.iloc[0]:.2f} deg, "
              f"different-envelope control "
              f"{summ.control_sep_median.iloc[0]:.2f} deg "
              f"-- the overlap is what the matched n measures")
        for (tag, cname, mode), g in summ.groupby(
                ["set_tag", "control", "matching"]):
            print(f"  {tag}  vs {cname} [{mode}]")
            for r in g.itertuples():
                if not np.isfinite(r.auc_signal_shallower):
                    print(f"    {r.statistic:<24} n {r.n_matched:5d}  "
                          "-- too few matches to report")
                    continue
                print(f"    {r.statistic:<24} n {r.n_matched:5d}  "
                      f"signal {r.signal_median:9.4f}  "
                      f"control {r.control_median:9.4f}  "
                      f"AUC {r.auc_signal_shallower:.4f}")
    else:
        print("\nNO MATCHED CONTROL ROWS -- Arm A is NOT reported.  A signal "
              "without its control is not a result.")

    if tmp is not None:
        report_arm_b(tmp)
    if kin is not None:
        report_arm_c(kin)

    write_manifest(
        probe_dir() / "probe_splitting_signals.manifest.json",
        build_manifest(
            step="W6b-probe",
            inputs=[links_path()],
            outputs=[pairs_path(), controls_path()],
            params={
                "note": "DIAGNOSTIC, outside the hashed stage chain. "
                        "Selects nothing; no rule may be adopted from it "
                        "without a prior pre-registration (hard rule 8, "
                        "decision D4).",
                "sets": [s["set_tag"] for s in sets],
                "arms": arms,
                "aperture_deg": APERTURE_DEG,
                "sweep_lat": SWEEP_LAT,
                "rot_offset_deg": ROT_OFFSET_DEG,
                "run_gap_days": RUN_GAP_DAYS, "pad_days": PAD_DAYS,
                "n_pair_epochs": int(len(sp)),
                "n_runs": int(len(runs)),
                "frames_swept": int(len(order)),
                "pair_epochs_dropped_one_observer": int(dropped)}))
    print(f"\ndone in {time.time() - t0:.1f}s")
    print("REMINDER: this selects nothing.  A splitting rule adopted from "
          "these numbers must be pre-registered on its own grounds first.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
