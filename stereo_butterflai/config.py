"""Load and hash ``config/project.yaml``.

The config hash is stamped into every product manifest.  Changing anything
under ``preregistered`` changes the hash, which is the point: it makes the
pre-registration of the threshold ladder and the rotation law checkable after
the fact rather than a claim in a paper.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Sequence

import yaml

__all__ = ["Config", "load_config", "config_hash", "section_hash", "repo_root",
           "CONFIG_PATH", "INGEST_SECTIONS", "GEOMETRY_SECTIONS",
           "PHOTOMETRY_SECTIONS", "PHOTOMETRY_Q_SECTIONS",
           "DETECT_SECTIONS", "UPGRADE_SECTIONS",
           "PROMOTION_SECTIONS", "TRACK_SECTIONS", "CROSSLINK_SECTIONS",
           "SURVIVAL_SECTIONS"]

REPO_ROOT = Path(__file__).resolve().parent.parent
CONFIG_PATH = REPO_ROOT / "config" / "project.yaml"


def repo_root() -> Path:
    return REPO_ROOT


@dataclass(frozen=True)
class Era:
    start: dt.date
    end: dt.date
    longitude_gap: float | None = None
    requires_mask: bool = False


@dataclass(frozen=True)
class Resources:
    max_workers: int
    max_memory_gb: float
    use_gpu: bool
    nice: int
    #: A recorded CEILING on GPUs, not a permission to use one.  The PI set it
    #: at 2 in W4; ``use_gpu`` stays false and :func:`_validate` still rejects
    #: true, so this bounds a thing the project does not do (hard rule 5, D8).
    max_gpus: int = 2


@dataclass(frozen=True)
class Preregistered:
    threshold_ladder: tuple[float, ...]
    min_area_deg2: tuple[float, ...]
    #: Pixels below this (DN/s) are a missing observer written as near-zero
    #: noise, not data -- defect D15.  See config/project.yaml for why it is
    #: a structural separator and not a tuned cut.
    low_signal_floor: float
    rotation_laws: tuple[str, ...]
    reference_rotation: str
    rotation_frame: str
    #: W3, pre-registered before the gate is run.  ``gate_max_sigma`` is the
    #: kill criterion itself: the spurious observer-locked longitude modulation
    #: in expected object counts, in Poisson sigma of the stacked counts.
    gate_max_sigma: float
    eps_unit_at_mu: float
    clv_extrapolation: str
    mu_floor_robustness: float
    winner_rule: str
    second_attempt: dict
    #: W4, pre-registered before the KMAS benchmark and the upgrade gate run.
    #: Carries the restricted ladder the PI licensed from W3b's PARTIAL
    #: verdict, the primary cell W5 tracks, the KMAS rules (recall only, and
    #: it selects nothing), and the upgrade's own ladder and promotion rule.
    detection: dict
    promotion: dict | None = None
    #: WHICH catalogue W5 tracks.  Separate from ``promotion`` on purpose:
    #: the promotion is a verdict about a systematic, this is a choice about
    #: completeness, and conflating them would let one rewrite the other.
    tracking: dict | None = None
    #: HOW W5 tracks: the association rule, the gap horizon, the identity
    #: policy and the drift-is-an-output rule.  Separate from ``tracking`` for
    #: the same reason ``tracking`` is separate from ``promotion`` -- one block
    #: per decision, so re-deciding one restamps only what depends on it.
    tracker: dict | None = None
    #: W6: how the EUV catalogue is joined to the KMAS sunspot reference, how
    #: defect D6 is repaired before that join carries identity, how a
    #: recurrence link may be asserted, and how the sunspot-likelihood score
    #: is fitted and tested for leakage.  Its own block, for the same reason
    #: ``tracker`` is separate from ``tracking``: one block per decision.
    crosslink: dict | None = None
    #: The splitting rule, registered BEFORE its threshold existed.  Its own
    #: block for the same reason ``crosslink`` is separate from ``tracker``:
    #: one block per decision.  ``threshold_pct`` is null until
    #: ``calibrate_splitting_rule.py`` derives it from the constants beside
    #: it, and it may never be set by hand -- see :func:`_validate`.
    splitting: dict | None = None
    #: W10 / Headline A: how a far-side passage is counted, and what counts
    #: as the same region across one.  Its own block for the same reason
    #: ``crosslink`` is separate from ``tracker``: one block per decision.
    #:
    #: IT SUPERSEDES ``tracker.survival_definition`` WITHOUT EDITING IT.
    #: That statistic is vacuous by construction (defect D26) -- a transit
    #: is DEFINED as a far-side run inside one track, so ``survived_transit``
    #: reads 1.0000 and no data could move it.  The numerator was never the
    #: problem; the denominator counted only the passages where the answer
    #: was already yes.  The old constant and column stay verbatim, as
    #: ``superseded_transfer_check`` did: a pre-registration that quietly
    #: loses the statistic it failed is not one.
    survival: dict | None = None


@dataclass(frozen=True)
class Config:
    project: str
    config_version: int
    era: dict[str, Era]
    archive: dict[str, Any]
    harvest: dict[str, Any]
    grid: dict[str, Any]
    geometry: dict[str, Any]
    photometry: dict[str, Any]
    detect: dict[str, Any]
    storage: dict[str, Any]
    paths: dict[str, Path]
    references: dict[str, Path]
    resources: Resources
    preregistered: Preregistered
    raw: dict[str, Any] = field(repr=False, default_factory=dict)

    def path(self, key: str) -> Path:
        """Absolute path for a ``paths`` entry.

        Relative entries resolve against ``$STEREO_BFLY_DATA`` if set, else the
        repo root -- which is on /d0.  /home has <10 GB free; never write there.
        """
        p = self.paths[key]
        if p.is_absolute():
            return p
        root = Path(os.environ.get("STEREO_BFLY_DATA", REPO_ROOT))
        return root / p


def _canonical(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {k: _canonical(obj[k]) for k in sorted(obj)}
    if isinstance(obj, (list, tuple)):
        return [_canonical(v) for v in obj]
    if isinstance(obj, (dt.date, dt.datetime)):
        return obj.isoformat()
    return obj


def config_hash(raw: dict[str, Any]) -> str:
    """Stable SHA-256 over the WHOLE config, insensitive to key order.

    This is the provenance record, and it is stamped into every manifest.  It
    is deliberately NOT what a resumable stage keys its ledger on -- see
    :func:`section_hash`.
    """
    blob = json.dumps(_canonical(raw), separators=(",", ":"), sort_keys=True)
    return hashlib.sha256(blob.encode()).hexdigest()


#: Config sections the FITS -> cube ingest actually depends on.
#:
#: ``preregistered.low_signal_floor`` is a LEAF, not the whole block.  Ingest
#: reads exactly one pre-registered constant -- the D15 no-data floor, via
#: ``io/fits_map.low_signal_floor`` -- and nothing else under that block.
#: Keying on the whole block made W3's gate pre-registration mark all 2928
#: ingested frames stale; see :func:`section_hash`.
INGEST_SECTIONS = ("archive", "grid", "preregistered.low_signal_floor")

#: Config sections the W2 geometry products actually depend on.
GEOMETRY_SECTIONS = ("geometry", "grid")

#: Config sections the W3 photometric products actually depend on.  The
#: pre-registered entries are named LEAF BY LEAF: the threshold ladder, the
#: gate criterion, the normalisation and the extrapolation rule all change what
#: W3 computes, so changing any of them must invalidate a finished W3 product
#: -- while the rotation laws, which only W5 reads, must not.  ``archive`` is
#: absent, so a harvest-side edit cannot make a fitted epsilon stale.
#: W3b, the second attempt at the gate.  A SUPERSET of PHOTOMETRY_SECTIONS plus
#: the second-attempt block, so the brightness-dependent stages resume on their
#: own key and -- critically -- adding that block did NOT restamp any W3
#: product: PHOTOMETRY_SECTIONS names preregistered leaves, never the block.
PHOTOMETRY_Q_SECTIONS = None   # filled in below, once PHOTOMETRY_SECTIONS exists

PHOTOMETRY_SECTIONS = (
    "photometry", "geometry", "grid",
    "preregistered.low_signal_floor",
    "preregistered.threshold_ladder",
    "preregistered.min_area_deg2",
    "preregistered.gate_max_sigma",
    "preregistered.eps_unit_at_mu",
    "preregistered.clv_extrapolation",
    "preregistered.mu_floor_robustness",
    "preregistered.winner_rule",
)

PHOTOMETRY_Q_SECTIONS = PHOTOMETRY_SECTIONS + (
    "preregistered.second_attempt",
)

#: Config sections the W4 detection products actually depend on.
#:
#: ``photometry`` is deliberately ABSENT.  A re-fit of epsilon must not
#: silently restamp a catalogue: which epsilon was used is recorded instead as
#: an input sha256 in the catalogue manifest, which is a stronger statement
#: than a hash of the settings that produced it.  ``geometry`` is absent for
#: the same reason -- the catalogue carries mu per object, not a dependency on
#: how mu was computed.
#:
#: ``preregistered`` is named leaf by leaf, never as a block (hard rule 12).
DETECT_SECTIONS = (
    "detect", "grid",
    "references.kmas_csv",
    "preregistered.threshold_ladder",
    "preregistered.min_area_deg2",
    "preregistered.low_signal_floor",
    "preregistered.detection",
)

#: Config sections W4 STAGE 5 -- the gated upgrade -- depends on.  A SUPERSET
#: of :data:`DETECT_SECTIONS`, because the upgrade's signal-recovery run reads
#: W3b's injected blob and quantile ladder out of ``preregistered.second_attempt``
#: and would otherwise be keyed on a hash that does not cover something it
#: reads -- the converse of defect D23, and the same silent fault.
#:
#: Separate from ``DETECT_SECTIONS`` for the W3b reason: naming the extra block
#: here restamps NOTHING.  Stages 1-4 keep their own key, so registering stage 5
#: does not declare 2446 finished shards or the catalogue stale.
UPGRADE_SECTIONS = DETECT_SECTIONS + (
    "preregistered.second_attempt",
)

#: Config sections the PROMOTED (adaptive) detection products depend on.
#:
#: A FOURTH key, and each of the three reasons is a product that must not go
#: stale.  ``DETECT_SECTIONS`` is untouched, so the baseline's 2446 shards and
#: its catalogue stay addressable and rebuildable -- they are the evidence
#: behind the gate transfer.  ``UPGRADE_SECTIONS`` is untouched, so stage 5's
#: own 2446 shards and the gate verdict that licensed this promotion do not
#: need two hours of re-running to stay readable.  And naming
#: ``preregistered.promotion`` here means an edit to the promoted primary
#: restamps the promoted catalogue and nothing else.
#:
#: ``preregistered.second_attempt`` is absent: the promoted detector reads the
#: conditioned cube, not the injection.
PROMOTION_SECTIONS = DETECT_SECTIONS + (
    "preregistered.promotion",
)

#: Config sections W5's TRACKS depend on.
#:
#: ``preregistered.tracking`` names WHICH catalogue W5 builds tracks from and
#: ``preregistered.tracker`` names HOW it tracks, so changing either must
#: restamp the tracks -- and nothing else.  Neither ``promotion`` nor
#: ``upgrade`` is here: re-deciding what W5 tracks cannot be allowed to stale
#: the promoted catalogue or the gate verdict, which were settled by rules of
#: their own before this choice existed.
#:
#: THE THREE ROTATION LEAVES ARE A CORRECTION, NOT A FLOURISH.  Until W5 they
#: appeared in NO section hash at all -- not here, not in
#: :data:`DETECT_SECTIONS`, and deliberately not in
#: :data:`PHOTOMETRY_SECTIONS` (pinned by
#: ``tests/test_photometry.py::test_rotation_laws_are_not_a_photometry_dependency``).
#: That was right while nothing read them.  W5 is the first reader: the tracker
#: predicts a gap-closing position from ``reference_rotation`` in
#: ``rotation_frame``, and reports sensitivity across ``rotation_laws``.
#: Leaving them out would key the tracks on a hash that does not cover
#: something the tracker reads -- the converse of defect D23, and the same
#: silent fault :data:`UPGRADE_SECTIONS` was split out to avoid.
TRACK_SECTIONS = DETECT_SECTIONS + (
    "preregistered.tracking",
    "preregistered.tracker",
    "preregistered.rotation_laws",
    "preregistered.reference_rotation",
    "preregistered.rotation_frame",
)


#: Config sections W6's CROSS-LINK products depend on.
#:
#: A SIXTH key.  W6 reads W5's tracks, so re-deciding what or how W5 tracks
#: must restamp the cross-link; and editing a cross-link rule must restamp W6
#: and nothing else -- not the 18 track sets, not W4's 2446 detection shards,
#: not the gate verdict that licensed the promotion.  Those were settled by
#: rules of their own before this block existed, and conventions section 9 is
#: the standing precedent: each decision gets its own constant, so re-deciding
#: one restamps only what depends on it.
#:
#: ``references.kmas_csv`` is already inside :data:`DETECT_SECTIONS` and is
#: therefore inherited rather than named again.  Naming it twice would be
#: defect D22 -- one constant written twice is two constants that can drift.
CROSSLINK_SECTIONS = TRACK_SECTIONS + (
    "preregistered.crosslink",
)


#: Config sections W10's SURVIVAL products depend on.
#:
#: A SEVENTH key, and :data:`TRACK_SECTIONS` rather than
#: :data:`CROSSLINK_SECTIONS` is the whole point: **W10 reads no KMAS
#: quantity at any point**.  The far side is where Headline A lives and the
#: sunspot record cannot reach it, so hard rule 8 and PI decision D4 do not
#: bite here -- and keying W10 on the cross-link would assert a dependency
#: that does not exist, which is defect D23's converse.
#:
#: ``preregistered.survival`` is named as a DOTTED LEAF, per hard rule 12:
#: registering Headline A must not stale W3's epsilon, W4's 2446 detection
#: shards, W5's 18 track sets or W6's cross-link.  Adding this block moves
#: ZERO published section hashes, and that is checked by
#: ``tests/test_config_and_resources.py`` and ``pipelines/verify_w10.py``.
SURVIVAL_SECTIONS = TRACK_SECTIONS + (
    "preregistered.survival",
)


def section_hash(raw: dict[str, Any], sections: Sequence[str]) -> str:
    """SHA-256 over NAMED SECTIONS of the config, same construction as above.

    WHY THIS EXISTS.  :func:`config_hash` covers the whole file, and W1's
    ingest ledger refused any row carrying a different one.  That is right in
    spirit -- "resumption must mean *this work is already done*" -- but wrong
    in scope: adding an unrelated block (W2's ``geometry:``) marked all 2928
    ingested frames stale even though nothing the ingest reads had changed.
    At W1 scale that is 76 seconds; after W4 it is a full detection re-run and
    after W7 a catalogue rebuild.

    So each stage declares the sections it depends on and keys its ledger on
    those, while the whole-file hash still rides in every manifest.
    Provenance answers "what was the entire config"; the section hash answers
    the narrower and genuinely useful question, "is this work still valid".

    A spec is either a whole block (``"grid"``) or a single leaf inside one
    (``"preregistered.low_signal_floor"``).  The leaf form exists because the
    block form was still too coarse: ``preregistered`` holds constants for
    several stages at once, so adding W3's gate pre-registration to it marked
    every W1-ingested frame stale although ingest reads only the D15 floor.
    Naming leaves is the same medicine as the W1 -> W2 split, one level down.

    Raises on an unknown section or leaf name, and on naming both a block and
    one of its leaves: a silent typo here would widen or narrow the ledger's
    idea of "done", which is the failure this guards.
    """
    sub: dict[str, Any] = {}
    for spec in sections:
        top, _, leaf = spec.partition(".")
        if top not in raw:
            raise KeyError(f"config has no section {top!r}; known: {sorted(raw)}")
        if not leaf:
            sub[top] = raw[top]
            continue
        block = raw[top]
        if not isinstance(block, dict) or leaf not in block:
            raise KeyError(
                f"config section {top!r} has no key {leaf!r}; known: "
                f"{sorted(block) if isinstance(block, dict) else type(block).__name__}"
            )
        # Nested under its own block, so naming a leaf and naming the whole
        # block can never collide into the same hash.
        sub.setdefault(top, {})
        if not isinstance(sub[top], dict) or sub[top] is raw[top]:
            raise KeyError(
                f"section spec {spec!r} conflicts with a whole-block spec for "
                f"{top!r}; name either the block or its leaves, not both"
            )
        sub[top][leaf] = block[leaf]
    blob = json.dumps(_canonical(sub), separators=(",", ":"), sort_keys=True)
    return hashlib.sha256(blob.encode()).hexdigest()


_CACHE: dict[Path, Config] = {}


def load_config(path: str | Path | None = None, *, reload: bool = False) -> Config:
    p = Path(path) if path is not None else CONFIG_PATH
    if not reload and p in _CACHE:
        return _CACHE[p]

    raw = yaml.safe_load(p.read_text())

    eras = {k: Era(**v) for k, v in raw["era"].items()}
    pre = raw["preregistered"]
    cfg = Config(
        project=raw["project"],
        config_version=raw["config_version"],
        era=eras,
        archive=raw["archive"],
        harvest=raw["harvest"],
        grid=raw["grid"],
        geometry=raw["geometry"],
        photometry=raw["photometry"],
        detect=raw.get("detect", {}),
        storage=raw["storage"],
        paths={k: Path(v) for k, v in raw["paths"].items()},
        references={k: Path(v) for k, v in raw["references"].items()},
        resources=Resources(**raw["resources"]),
        preregistered=Preregistered(
            threshold_ladder=tuple(pre["threshold_ladder"]),
            min_area_deg2=tuple(pre["min_area_deg2"]),
            low_signal_floor=float(pre["low_signal_floor"]),
            rotation_laws=tuple(pre["rotation_laws"]),
            reference_rotation=pre["reference_rotation"],
            rotation_frame=pre["rotation_frame"],
            gate_max_sigma=float(pre["gate_max_sigma"]),
            eps_unit_at_mu=float(pre["eps_unit_at_mu"]),
            clv_extrapolation=str(pre["clv_extrapolation"]),
            mu_floor_robustness=float(pre["mu_floor_robustness"]),
            winner_rule=str(pre["winner_rule"]),
            second_attempt=dict(pre.get("second_attempt", {})),
            promotion=(dict(pre["promotion"]) if pre.get("promotion") else None),
            tracking=(dict(pre["tracking"]) if pre.get("tracking") else None),
            tracker=(dict(pre["tracker"]) if pre.get("tracker") else None),
            crosslink=(dict(pre["crosslink"]) if pre.get("crosslink")
                       else None),
            splitting=(dict(pre["splitting"]) if pre.get("splitting")
                       else None),
            survival=(dict(pre["survival"]) if pre.get("survival")
                      else None),
            detection=dict(pre.get("detection", {})),
        ),
        raw=raw,
    )

    _validate(cfg)
    _CACHE[p] = cfg
    return cfg


def _machine_cores() -> int:
    """Cores this process may use, from the scheduler affinity mask.

    Hard rule 4 forbids the ``os`` core-counting call by name, and the guard in
    ``tests/test_photometry.py`` is a plain substring scan -- so this docstring
    does not spell it either.  Affinity is the better question anyway: it is
    what this process may actually run on, not what the box has.

    The caps live here rather than in ``resources`` because ``resources``
    imports ``config``; probing the machine from the other side would be a
    circular import.
    """
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:                      # pragma: no cover - non-Linux
        return 64


def _machine_memory_gb() -> float:
    """Total system memory, GB, from ``/proc/meminfo``."""
    try:
        with open("/proc/meminfo") as fh:
            for line in fh:
                if line.startswith("MemTotal:"):
                    return int(line.split()[1]) / 1024 / 1024
    except OSError:                             # pragma: no cover - non-Linux
        pass
    return 1007.0                               # this machine, as measured


def _validate(cfg: Config) -> None:
    g = cfg.grid
    if g["trust_header_wcs"]:
        raise ValueError(
            "grid.trust_header_wcs must be false: the FITS WCS is wrong on "
            "both axes (defect D1, docs/known_dirt.md)"
        )
    n, w, b = g["native"], g["working"], g["working"]["block"]
    if (n["nlon"] - 1) // b != w["nlon"] or (n["nlat"] - 1) // b != w["nlat"]:
        raise ValueError("grid native/working/block are inconsistent")
    r = cfg.resources
    if r.use_gpu:
        raise ValueError("resources.use_gpu must be false; this project uses no GPU")
    # PI instruction, W4: 50% of CPU and RAM, and at most 2 GPUs.  Tightened
    # from the 2/3 this project ran under through W3b.
    _cores = _machine_cores()
    if not 0 < r.max_workers <= _cores // 2:
        raise ValueError(
            f"resources.max_workers={r.max_workers} breaches the shared-machine "
            f"cap of 50% of the {_cores} cores"
        )
    _mem = _machine_memory_gb()
    if not 0 < r.max_memory_gb <= _mem / 2:
        raise ValueError(
            f"resources.max_memory_gb={r.max_memory_gb} breaches the "
            f"shared-machine cap of 50% of {_mem:.0f} GB"
        )
    if not 0 <= r.max_gpus <= 2:
        raise ValueError(
            f"resources.max_gpus={r.max_gpus} is outside 0..2 (PI instruction)"
        )
    h = cfg.harvest
    if not 0 < h["connections"] <= 8:
        raise ValueError(
            f"harvest.connections={h['connections']} is outside 1..8; "
            "solar.jhuapl.edu is a public host with no stated rate policy"
        )
    if h["expected_bytes"] != 2880 + -(-(3601 * 1801 * 4) // 2880) * 2880:
        raise ValueError(
            "harvest.expected_bytes does not match one 2880-byte header block "
            "plus a padded 3601 x 1801 float32 image"
        )
    p = cfg.preregistered
    if p.reference_rotation not in p.rotation_laws:
        raise ValueError("preregistered.reference_rotation is not in rotation_laws")
    if len(p.rotation_laws) < 3:
        raise ValueError("at least 3 rotation laws are required for the W5 sensitivity report")
    # D15: the floor must sit well below any real quiet Sun (~215-430 DN/s over
    # the series) and above the near-zero noise a missing observer is written
    # as.  The measured separation is 21.6 DN/s (lowest healthy pixel) against
    # -210 DN/s (lowest affected pixel), so anything in 0 < floor < 20 is the
    # same classifier; a value outside that is a mistake, not a choice.
    if not 0.0 < p.low_signal_floor < 20.0:
        raise ValueError(
            "preregistered.low_signal_floor must lie in (0, 20) DN/s; "
            f"got {p.low_signal_floor}"
        )

    # ------------------------------------------------------------- geometry
    g2 = cfg.geometry
    if g2["carrington_source"] != "sunpy":
        raise ValueError(
            "geometry.carrington_source must be 'sunpy': SPICE supplies the "
            "position vector and sunpy supplies the Carrington convention, "
            "and this project defines Carrington in exactly one place "
            "(docs/conventions.md section 1)"
        )
    if g2["ephemeris_source"] != "spice":
        raise ValueError(
            "geometry.ephemeris_source must be 'spice': the product is built "
            "offline from mirrored kernels.  JPL Horizons is the cross-check "
            "in verify_w2.py and must never sit in the build path, or an "
            "unattended run can stall on a web service being down"
        )
    if not g2["kernels"]:
        raise ValueError("geometry.kernels is empty")
    for k in g2["kernels"]:
        if not isinstance(k.get("bytes"), int) or k["bytes"] <= 0:
            raise ValueError(
                f"geometry kernel {k.get('path')!r} needs an exact positive "
                "'bytes'; the exact size is what verifies every download"
            )
    if set(g2["naif_ids"]) - set(g2["observers"]):
        raise ValueError("geometry.naif_ids names an observer not in geometry.observers")
    if "Earth" not in g2["observers"]:
        raise ValueError("geometry.observers must include Earth (the SDO/AIA component)")
    if not 0 < float(g2["horizons_tol_deg"]) < 1.0:
        raise ValueError(
            "geometry.horizons_tol_deg must lie in (0, 1) deg: it is a "
            "two-independent-ephemerides agreement test, not a sanity check"
        )
    if not 0 < int(g2["seam_sample"]):
        raise ValueError("geometry.seam_sample must be positive")
    if not 0 < float(g2["seam_lat_limit"]) <= cfg.grid["analysis_lat_limit"]:
        raise ValueError(
            "geometry.seam_lat_limit must be positive and within "
            "grid.analysis_lat_limit"
        )

    # ----------------------------------------------------------- photometry
    ph = cfg.photometry
    mb, lb = ph["mu_bins"], ph["lat_bins"]
    if not (0.0 <= mb["lo"] < mb["hi"] <= 1.0 and 0 < mb["width"] <= 0.1):
        raise ValueError(
            "photometry.mu_bins must cover a sub-range of [0, 1] in steps of "
            "at most 0.1; mu is a cosine, not an angle"
        )
    if lb["hi"] > cfg.grid["analysis_lat_limit"]:
        raise ValueError(
            f"photometry.lat_bins.hi={lb['hi']} exceeds "
            f"grid.analysis_lat_limit={cfg.grid['analysis_lat_limit']}: the "
            "efficiency field may not be fitted where the science is not done"
        )
    if not 0 < ph["tracer_percentile"] < 50:
        raise ValueError(
            "photometry.tracer_percentile must be a LOW percentile in (0, 50). "
            "The median is active-region-contaminated at exactly the mu values "
            "that matter: measured on 120 frames, per-frame median CLV curves "
            "are non-monotone and change sign between frames, while the p10 "
            "stack is monotone and agrees across observers to 2-4%"
        )
    if ph["tracer_percentile"] in ph["tracer_variants"]:
        raise ValueError(
            "photometry.tracer_percentile must not be repeated in "
            "tracer_variants; the primary and its robustness variants are "
            "reported as different columns and must be distinguishable"
        )
    if float(ph["decompose_lat_limit"]) > cfg.grid["analysis_lat_limit"]:
        raise ValueError(
            "photometry.decompose_lat_limit exceeds grid.analysis_lat_limit"
        )
    if int(ph["decompose_max_mode"]) < 6:
        raise ValueError(
            "photometry.decompose_max_mode must be at least 6: hazard H1 is "
            "reported as |FFT| for m = 1..6 in the scoping measurement and the "
            "W3 number must be comparable to it"
        )
    if not ph["model_family"]:
        raise ValueError("photometry.model_family is empty")
    if not 0 < float(ph["model_select_tol"]) < 1:
        raise ValueError("photometry.model_select_tol must lie in (0, 1)")
    if not 8 <= int(ph["gate_lon_bins"]) <= 360:
        raise ValueError(
            "photometry.gate_lon_bins must lie in 8..360; it sets the "
            "resolution at which the gate looks for a spurious longitude "
            "modulation, and too few bins would hide one inside a bin"
        )
    if ph["model_family"][0] != "aft":
        raise ValueError(
            "photometry.model_family must start with 'aft': the only published "
            "304 number is I(mu) = I_c [1 + 0.36 (1 - mu)], and the simplest "
            "model tried must be the one that is directly comparable to it"
        )

    # ------------------------------------------------ W4 pre-registration
    det = p.detection
    if det:
        ladder = {float(x) for x in p.threshold_ladder}
        floors = {float(x) for x in p.min_area_deg2}
        lic = [tuple(map(float, c)) for c in det["licensed_cells"]]
        exc = [tuple(map(float, c)) for c in det["excluded_cells"]]
        every = {(r, a) for r in ladder for a in floors}
        if set(lic) | set(exc) != every:
            raise ValueError(
                "preregistered.detection licensed + excluded cells must be "
                "EXACTLY the ladder x area-floor grid: a cell that is neither "
                "would be silently un-reported"
            )
        if set(lic) & set(exc):
            raise ValueError("a cell cannot be both licensed and excluded")
        if not lic:
            raise ValueError(
                "preregistered.detection.licensed_cells is empty; Headline B "
                "has no operating point and W4 must not run"
            )
        pr = det["primary"]
        if (float(pr["rung"]), float(pr["min_area_deg2"])) not in set(lic):
            raise ValueError(
                f"preregistered.detection.primary {pr['rung']}x/"
                f"{pr['min_area_deg2']}deg2 is not a LICENSED cell; the "
                "catalogue W5 tracks must sit on a cell that passed the gate"
            )
        if det["kmas"]["may_select"]:
            raise ValueError(
                "preregistered.detection.kmas.may_select must be false. KMAS "
                "is near-side only, and the near side rotates in Carrington "
                "longitude at exactly the Carrington rate -- hazard H1's "
                "period. Letting it choose an operating point would "
                "reintroduce H1 through the back door (PI decision D4)"
            )
        if det["kmas"]["condition_on"] != "mu_to_winner":
            raise ValueError(
                "preregistered.detection.kmas.condition_on must be "
                "'mu_to_winner': recall conditioned on distance from the "
                "sub-Earth point is OUTLINE section 6's named failure mode"
            )
        if not det["upgrade"]["k_ladder"]:
            raise ValueError("preregistered.detection.upgrade.k_ladder is empty")

    promo = getattr(p, "promotion", None)
    if promo:
        ladder = [float(k) for k in p.detection["upgrade"]["k_ladder"]]
        floors = [float(f) for f in p.min_area_deg2]
        lic = [tuple(map(float, c)) for c in promo["licensed_cells"]]
        exc = [tuple(map(float, c)) for c in promo["excluded_cells"]]
        if set(lic) | set(exc) != {(k, a) for k in ladder for a in floors}:
            raise ValueError(
                "preregistered.promotion licensed + excluded cells must be "
                "EXACTLY the k ladder x area-floor grid")
        if set(lic) & set(exc):
            raise ValueError("a cell cannot be both licensed and excluded")
        pr = promo["primary"]
        if (float(pr["rung"]), float(pr["min_area_deg2"])) not in set(lic):
            raise ValueError(
                "preregistered.promotion.primary is not a licensed cell")
        if float(pr["rung"]) not in ladder:
            raise ValueError(
                f"preregistered.promotion.primary.rung {pr['rung']} is not on "
                f"the pre-registered k ladder {ladder}; the promoted primary "
                "must be a cell the gate actually scored")
        if pr["detector"] != "adaptive":
            raise ValueError(
                "preregistered.promotion.primary.detector must be 'adaptive'; "
                "the promotion block exists only to carry the upgrade")
        if not promo.get("keep_baseline_catalogue", False):
            raise ValueError(
                "preregistered.promotion.keep_baseline_catalogue must be "
                "true: the baseline catalogue is the evidence the W3b gate "
                "was measured on, and deleting it would make the promotion "
                "unauditable")

    trk = getattr(p, "tracking", None)
    if trk:
        # The tracking choice must name a cell that EXISTS and is licensed for
        # the detector it names -- otherwise W5 would track a catalogue nobody
        # has gated, or one the W3b restriction excluded.
        if trk["detector"] not in ("baseline", "adaptive"):
            raise ValueError(
                f"preregistered.tracking.detector {trk['detector']!r} is "
                "neither 'baseline' nor 'adaptive'")
        cell = (float(trk["rung"]), float(trk["min_area_deg2"]))
        if trk["detector"] == "baseline":
            lic_t = {(float(r), float(a))
                     for r, a in p.detection["licensed_cells"]}
            where = "preregistered.detection.licensed_cells"
        else:
            lic_t = {(float(r), float(a))
                     for r, a in (promo or {}).get("licensed_cells", [])}
            where = "preregistered.promotion.licensed_cells"
        if cell not in lic_t:
            raise ValueError(
                f"preregistered.tracking names {cell}, which is not in "
                f"{where}.  W5 may only track a cell its own detector's "
                "pre-registered rule licensed; the W3b restriction and the "
                "promotion both live in those lists.")
        # Choosing what to track is NOT re-deciding the promotion.  If this
        # block could flip `promoted`, a completeness measurement would be
        # rewriting a gate verdict -- the exact move decision D4 forbids.
        if trk.get("revokes_promotion", False):
            raise ValueError(
                "preregistered.tracking.revokes_promotion must be false.  The "
                "promotion was decided by a pre-registered gate rule; a "
                "choice of tracking catalogue, made on completeness, may not "
                "overturn it.  To revoke a promotion, re-register the gate.")
        if promo and not promo.get("keep_baseline_catalogue", False):
            raise ValueError(
                "tracking a catalogue requires keep_baseline_catalogue")

    # --------------------------------------- W5 pre-registration: the TRACKER
    trkr = getattr(p, "tracker", None)
    if trkr:
        # The association rule is named, not described, so a future change of
        # rule is a change to a pre-registered constant rather than an edit to
        # a function.  DeForest et al. (2007) is the canonical solar rule.
        if trkr["rule"] != "mutual_max_overlap":
            raise ValueError(
                f"preregistered.tracker.rule is {trkr['rule']!r}; W5 "
                "implements 'mutual_max_overlap' (DeForest et al. 2007).  "
                "A different rule is a re-registration, not a config edit.")
        if trkr["overlap_measure"] != "cos_lat_area_deg2":
            raise ValueError(
                "preregistered.tracker.overlap_measure must be "
                "'cos_lat_area_deg2'.  A pixel count weights a region at "
                "|lat| 50 down by a third against an equatorial one, on the "
                "same axis W5 reports drift against.")
        # Prediction only, and only where it is needed.  Fitting a rotation
        # law to the data the longitude statistic is then computed on is the
        # 2003 error (hard rule 7); so is quietly letting a measured drift
        # become an input.
        if trkr["predict_for"] != "gap_closing_only":
            raise ValueError(
                "preregistered.tracker.predict_for must be "
                "'gap_closing_only': frame-to-frame drift is at most 0.52 "
                "deg per 12 h step, under one working pixel, so prediction "
                "buys nothing there and only widens what the law can touch.")
        if trkr["rotation_law"] not in p.rotation_laws:
            raise ValueError(
                f"preregistered.tracker.rotation_law "
                f"{trkr['rotation_law']!r} is not in "
                f"preregistered.rotation_laws {list(p.rotation_laws)}")
        if trkr["drift"] != "measured_and_reported_never_fed_back":
            raise ValueError(
                "preregistered.tracker.drift must read "
                "'measured_and_reported_never_fed_back'.  W5 fits each "
                "track's own drift and REPORTS it; feeding a measured rate "
                "back into prediction is the 2003 error (hard rule 7), and "
                "the rule is enforced structurally as well as here.")
        # The horizon must be ON the ladder it is reported across, or the
        # primary is a point nobody plotted.
        ladder = [int(g) for g in trkr["gap_ladder"]]
        if int(trkr["max_gap_frames"]) not in ladder:
            raise ValueError(
                f"preregistered.tracker.max_gap_frames "
                f"{trkr['max_gap_frames']} is not in gap_ladder {ladder}; "
                "the primary horizon must be one of the rungs it is reported "
                "across")
        if sorted(ladder) != ladder or len(set(ladder)) != len(ladder):
            raise ValueError(
                "preregistered.tracker.gap_ladder must be sorted and unique")
        if min(ladder) < 0:
            raise ValueError("a gap horizon cannot be negative")
        # Two policies, and they must be two.  The whole point is that the
        # tracker's identity rule is a reported covariate rather than a hidden
        # assumption (hazard H3), which needs an actual alternative.
        policies = ("strict", "dominant_parent")
        for key in ("identity_policy", "identity_alternate", "drift_policy"):
            if trkr[key] not in policies:
                raise ValueError(
                    f"preregistered.tracker.{key} is {trkr[key]!r}; must be "
                    f"one of {policies}")
        if trkr["identity_policy"] == trkr["identity_alternate"]:
            raise ValueError(
                "preregistered.tracker.identity_policy and "
                "identity_alternate must differ: reporting a result under "
                "one policy 'and' the same policy is not a sensitivity.")
        if not 0.0 < float(trkr["merge_split_min_fraction"]) < 1.0:
            raise ValueError(
                "preregistered.tracker.merge_split_min_fraction must lie in "
                "(0, 1)")
        if not 0.0 < float(trkr["near_side_half_angle_deg"]) <= 90.0:
            raise ValueError(
                "preregistered.tracker.near_side_half_angle_deg must lie in "
                "(0, 90]; 90 is the definition W4's KMAS benchmark uses")

    # --------------------------------------- W6 pre-registration: CROSS-LINK
    sp = getattr(p, "splitting", None)
    if sp is not None:
        # The rule may not be calibrated on the sunspot record.  KMAS is
        # near-side only and the near side rotates at hazard H1's period, so
        # a threshold tuned to minimise blending would write an m = 3 term
        # into the object definition Headline B exists to measure.
        if sp.get("may_use_kmas", True):
            raise ValueError(
                "preregistered.splitting.may_use_kmas must be false.  The "
                "threshold is calibrated on the different-envelope control, "
                "whose verdict comes from EUV connectivity; agreement with "
                "KMAS is an OUTCOME of the rule, never its target (hard "
                "rule 8, PI decision D4).")
        if not sp.get("agreement_is_outcome", False):
            raise ValueError(
                "preregistered.splitting.agreement_is_outcome must be true.")
        # The rank form only.  The same depth in quiet-Sun units separates at
        # AUC 0.5824 against 0.9835 -- it is the number a reader computes
        # first and the one that does not work.
        if sp.get("field_unit_form_licensed", True):
            raise ValueError(
                "preregistered.splitting.field_unit_form_licensed must be "
                "false.  Only the WITHIN-FRAME PERCENTILE form of the saddle "
                "depth transfers; the field-unit form separates at AUC "
                "0.5824 (splitting note section 3).")
        # Changing the object definition invalidates both measurements that
        # were made on the old one.  Neither may be assumed to transfer.
        for k in ("requires_gate_rerun", "requires_recall_rerun"):
            if not sp.get(k, False):
                raise ValueError(
                    f"preregistered.splitting.{k} must be true.  A splitting "
                    "rule changes what an object IS, so the W3b gate verdict "
                    "and the KMAS recall curve belong to the old detector "
                    "and do not transfer (PI decision D1, hard rule 8).")
        # THE THRESHOLD IS DERIVED.  Every quantity that determines it is
        # registered above, so a hand-set value would be a number with no
        # procedure behind it -- which is the opposite of a pre-registration.
        thr = sp.get("threshold_pct", None)
        if thr is not None and not isinstance(thr, (int, float)):
            raise ValueError(
                "preregistered.splitting.threshold_pct must be null (not yet "
                "calibrated) or the number calibrate_splitting_rule.py "
                "derived.  It is never set by hand.")
        if not (0.0 < float(sp.get("target_false_merge_rate", 0)) < 0.5):
            raise ValueError(
                "preregistered.splitting.target_false_merge_rate must lie in "
                "(0, 0.5).")

    # ------------------------------------- W10 pre-registration: HEADLINE A
    sv = getattr(p, "survival", None)
    if sv is not None:
        # The far side is where Headline A lives and KMAS cannot reach it,
        # so no sunspot quantity enters W10 at any point.  Letting one in
        # would put a near-side statistic -- which rotates at exactly the
        # Carrington rate, hazard H1's period -- underneath the headline.
        if sv.get("may_use_kmas", True):
            raise ValueError(
                "preregistered.survival.may_use_kmas must be false.  KMAS is "
                "near-side only and Headline A is measured on the far side; "
                "no sunspot quantity enters W10 (hard rule 8, decision D4).")

        # D26 is the reason this block exists.  A config that denies it has
        # lost the thread entirely.
        if not sv.get("is_vacuous_check", False):
            raise ValueError(
                "preregistered.survival.is_vacuous_check must be true.  "
                "tracker.survival_definition reads 1.0000 under both "
                "policies by construction (defect D26); this block exists "
                "to replace its DENOMINATOR, and it supersedes it in place "
                "rather than editing it.")

        # THE ONE RULE W10 MUST NOT BREAK.  Selecting the denominator on
        # anything that happens after the crossing rebuilds D26 in a new
        # shape: the denominator would again contain only the passages the
        # tracker survived.
        q = dict(sv.get("qualifier") or {})
        if q.get("may_use_post_crossing_information", True):
            raise ValueError(
                "preregistered.survival.qualifier."
                "may_use_post_crossing_information must be false.  A "
                "denominator selected on what happens AFTER the crossing "
                "contains only the passages identity already survived, "
                "which is defect D26 rebuilt in a new shape.")

        # The gate can halt W10, and it may not be made advisory by an edit.
        g = dict(sv.get("terminator_gate") or {})
        for k in ("enforced", "halts_w10"):
            if not g.get(k, False):
                raise ValueError(
                    f"preregistered.survival.terminator_gate.{k} must be "
                    "true.  The detector picks the best observer per cell "
                    "and has no idea where Earth is, so deaths locked to "
                    "the Earth-terminator would mean the viewpoint has "
                    "leaked into the object definition and every survival "
                    "definition is confounded.")
        if g.get("significance_from") == "poisson":
            raise ValueError(
                "preregistered.survival.terminator_gate.significance_from "
                "must not be a Poisson floor: that is the sd of a COUNT, "
                "and on a mean probability it returned 0.015 sigma for a 7% "
                "modulation -- quietly, in the reassuring direction (D30).")

        # All three rungs, or the ladder is not a ladder.  The headline is
        # one of them and must be named.
        rungs = ("s1_track_identity", "s2_lineage_connectivity",
                 "s3_spatial_recurrence")
        got = tuple(sv.get("definitions") or ())
        missing = [r for r in rungs if r not in got]
        if missing:
            raise ValueError(
                "preregistered.survival.definitions must contain all of "
                f"{rungs}; missing {missing}.  All three are computed for "
                "every passage row so the ladder is a property of ONE "
                "table, and a bound that is dropped is a bound that cannot "
                "be quoted against the headline.")
        if sv.get("primary_definition") not in rungs:
            raise ValueError(
                "preregistered.survival.primary_definition must be one of "
                f"{rungs}.")

        # S3's tolerance is DERIVED from the place-matched null, at the
        # width where the chance-match rate hits its target.  A hand-set
        # value is a number with no procedure behind it, which is the
        # opposite of a pre-registration.  The splitting rule's
        # `threshold_pct` is the precedent.
        s3 = dict(sv.get("s3") or {})
        for k in ("tolerance_lat_deg", "tolerance_lon_deg"):
            v = s3.get(k, 0)
            if v is not None and not isinstance(v, (int, float)):
                raise ValueError(
                    f"preregistered.survival.s3.{k} must be null (not yet "
                    "derived) or the number the place-matched null gives at "
                    "chance_match_target.  It is never set by hand.")
        if not 0.0 < float(s3.get("chance_match_target", 0)) < 1.0:
            raise ValueError(
                "preregistered.survival.s3.chance_match_target must lie in "
                "(0, 1).")

        # Purity is W6's answer to W6's problem, and it carries W6's rule.
        if sv.get("purity_is_a_cut", True):
            raise ValueError(
                "preregistered.survival.purity_is_a_cut must be false.  "
                "Purity is a COLUMN -- a complex that carries six identities "
                "round the back is a measurement about complexes, not a row "
                "to delete (hard rule 19's shape, W6 decision D4).")

        # An epoch shuffle is not a null for autocorrelated series (D33),
        # and a p that is reported as a z has thrown away the empirical
        # distribution that made it honest.
        nl = dict(sv.get("nulls") or {})
        if "epoch_shuffle" in tuple(nl.get("surrogates") or ()):
            raise ValueError(
                "preregistered.survival.nulls.surrogates must not contain "
                "epoch_shuffle: it destroys the autocorrelation it should "
                "preserve, and on unrelated AR(1) pairs at a nominal 0.05 "
                "it rejects at 0.27 when lag-1 is 0.85 (defect D33).")
        if not nl.get("p_is_empirical", False):
            raise ValueError(
                "preregistered.survival.nulls.p_is_empirical must be true "
                "(defect D33).")
        if not nl.get("validate_on_h0", False):
            raise ValueError(
                "preregistered.survival.nulls.validate_on_h0 must be true.  "
                "A null that is not checked is an assumption; W6's came "
                "back at 0.0380 against a nominal 0.0500.")

        # Both denominators, always.  The all-tracks rate is 1.018 because
        # most tracks never leave the near side, and quoting either alone
        # misrepresents what the identity layer buys.
        ee = dict(sv.get("earth_equivalent") or {})
        if not ee.get("report_both_denominators", False):
            raise ValueError(
                "preregistered.survival.earth_equivalent."
                "report_both_denominators must be true: the rate over "
                "passages and the rate over all tracks are different "
                "statements and neither may be quoted alone.")

        # The gate's threshold may not be relaxed, and the decision taken
        # on its outcome may not quietly become one.  Both are pinned here
        # so loosening either is a visible edit to a tested rule.
        gv = dict(sv.get("gate_verdict") or {})
        if gv:
            if float(g.get("max_sigma", 0)) != 3.0:
                raise ValueError(
                    "preregistered.survival.terminator_gate.max_sigma must "
                    "stay 3.0.  The gate failed on the baseline set and the "
                    "headline moved to the set that PASSED it; changing the "
                    "threshold as well would convert that decision into a "
                    "loosened gate, which is the move the splitting rule's "
                    "mis-specified floor was NOT allowed to make.")
            if gv.get("threshold_was_relaxed", True):
                raise ValueError(
                    "preregistered.survival.gate_verdict."
                    "threshold_was_relaxed must be false.")
            if not gv.get("decided_after_the_gate", False):
                raise ValueError(
                    "preregistered.survival.gate_verdict."
                    "decided_after_the_gate must be true: it WAS decided "
                    "after the gate ran, and a pre-registration that "
                    "misdates its own amendments is not one.")

        # NO RATE MAY BE REGISTERED.  The constants are chosen before the
        # measurement; a rate in this block would mean one was not.
        # Two registered constants legitimately end in `_rate`: the null's
        # nominal rejection rate, and the flag asserting no rate exists yet.
        allowed = {"h0_nominal_rate", "registered_before_any_rate"}
        bad = sorted(k for k in sv
                     if k.endswith("_rate") and k not in allowed)
        if bad:
            raise ValueError(
                f"preregistered.survival must contain no measured rate; "
                f"found {bad}.  Constants are registered here, results are "
                "published in docs/results/w10-survival.md.")

    xl = getattr(p, "crosslink", None)
    if xl:
        # Hard rule 8 / decision D4, restated where W6 can reach it.  KMAS is
        # near-side only and the near side rotates in Carrington longitude at
        # exactly the Carrington rate -- hazard H1's period -- so letting it
        # remove anything would reintroduce H1 through the back door.
        if xl.get("may_select", True):
            raise ValueError(
                "preregistered.crosslink.may_select must be false.  W6 "
                "cross-links and scores; it never filters the catalogue on a "
                "KMAS match or its absence (hard rule 8, PI decision D4).")
        if xl["match_rule"] != "footprint_containment":
            raise ValueError(
                f"preregistered.crosslink.match_rule is {xl['match_rule']!r}; "
                "OUTLINE section 6(a) asks whether the group falls INSIDE the "
                "object's footprint.  A radius or a bounding box is a "
                "different rule and a re-registration, not a config edit.")
        if xl["condition_on"] != "mu_to_winner":
            raise ValueError(
                "preregistered.crosslink.condition_on must be 'mu_to_winner'. "
                "A far-side object at STEREO-A disk centre is seen under "
                "BETTER geometry than a near-side object at Earth's limb; "
                "conditioning on distance from the sub-Earth point instead is "
                "OUTLINE section 6's named failure mode.")
        if not 0.0 < float(xl["near_side_half_angle_deg"]) <= 90.0:
            raise ValueError(
                "preregistered.crosslink.near_side_half_angle_deg must lie in "
                "(0, 90]")
        if trkr and (float(xl["near_side_half_angle_deg"])
                     != float(trkr["near_side_half_angle_deg"])):
            raise ValueError(
                "preregistered.crosslink.near_side_half_angle_deg disagrees "
                "with preregistered.tracker.near_side_half_angle_deg.  Two "
                "near-side definitions in one project is defect D22's shape: "
                "a track's far-side passage and a group's near-side epoch "
                "would be measured against different hemispheres.")

        # ---- D6 ----
        rep = xl["kmas_id_repair"]
        if rep["uses_euv"]:
            raise ValueError(
                "preregistered.crosslink.kmas_id_repair.uses_euv must be "
                "false.  EUV continuity is the EVIDENCE for a recurrence "
                "assertion; letting it also decide which KMAS ids to split "
                "would make the recurrence table circular.")
        if rep["rule"] != "observation_gap":
            raise ValueError(
                f"preregistered.crosslink.kmas_id_repair.rule is "
                f"{rep['rule']!r}; W6 implements 'observation_gap'.")
        # The measured empty band is (8.00, 309.01) days: the largest gap
        # inside a continuous observation run against the smallest gap that is
        # id reuse.  Any value inside it is the SAME classifier, which is what
        # makes this a structural separator rather than a tuned cut -- the
        # low_signal_floor argument (D15) one file over.  A value outside it is
        # a mistake, not a choice.
        if not 8.0 < float(rep["max_gap_days"]) < 309.0:
            raise ValueError(
                f"preregistered.crosslink.kmas_id_repair.max_gap_days="
                f"{rep['max_gap_days']} falls outside the measured empty band "
                "(8.00, 309.01) days that separates a continuous KMAS "
                "observation run from id reuse")

        # ---- the recurrence product ----
        rec = xl["recurrence"]
        pol = tuple(rec["policies"])
        if set(pol) != {"strict", "dominant_parent"}:
            raise ValueError(
                "preregistered.crosslink.recurrence.policies must be both "
                "pre-registered identity policies.  Asserting that two "
                "sunspot groups are one region under a SINGLE policy puts a "
                "free parameter under a published data product; hazard H3 "
                "says the policy can decide the answer.")
        if int(rec["min_rotations_apart"]) < 1:
            raise ValueError(
                "preregistered.crosslink.recurrence.min_rotations_apart must "
                "be at least 1: a 'recurrence' inside one rotation is the "
                "group KMAS was already tracking, not a repaired identity")
        if not rec["keep_full_table"]:
            raise ValueError(
                "preregistered.crosslink.recurrence.keep_full_table must be "
                "true.  The published product is the `clean` subset; deleting "
                "the rest would make the restriction invisible and "
                "unauditable, which is the argument that keeps 1.6x / 4 deg2 "
                "in the W4 catalogue with licensed = False.")
        if rec["is_survival_statistic"]:
            raise ValueError(
                "preregistered.crosslink.recurrence.is_survival_statistic "
                "must be false.  A recurrence link exists only where identity "
                "ALREADY carried across the passage, so it cannot count the "
                "failures -- defect D26's shape exactly (W5 report section 6). "
                "A real survival denominator is a pre-registration decision.")

        # ---- the score ----
        sc = xl["score"]
        if sc.get("may_select", True):
            raise ValueError(
                "preregistered.crosslink.score.may_select must be false: the "
                "sunspot-likelihood score is an analysis covariate, used as a "
                "weight or a stratification variable, NEVER as a cut (PI "
                "direction, OUTLINE section 0)")
        if sc["granularity"] != "track":
            raise ValueError(
                "preregistered.crosslink.score.granularity must be 'track': "
                "W6 runs after tracking so that every judgement is made on a "
                "whole track rather than one frame (OUTLINE section 7)")
        if sc["split_sample"] != "carrington_rotation_parity":
            raise ValueError(
                "preregistered.crosslink.score.split_sample must be "
                "'carrington_rotation_parity'.  Rows inside one track are not "
                "independent, so a random split leaks the answer across the "
                "fold boundary; this is W3b's guard 2, one workstream later.")
        if "n_near_side_nodes" not in sc["features"]:
            raise ValueError(
                "preregistered.crosslink.score.features must include "
                "'n_near_side_nodes'.  It is the EXPOSURE term: without it a "
                "track that was briefly on the near side is scored spotless "
                "for lack of chances rather than for lack of spots.")
        if int(sc["quintiles"]) < 2:
            raise ValueError(
                "preregistered.crosslink.score.quintiles must be at least 2")

        # ---- the three mandatory mitigations ----
        lk = xl["leakage"]
        if lk["condition_on"] != "mu_to_winner":
            raise ValueError(
                "preregistered.crosslink.leakage.condition_on must be "
                "'mu_to_winner' (mitigation 1, OUTLINE section 6(c))")
        if not 0.0 < float(lk["near_limb_mu_max"]) < 1.0:
            raise ValueError(
                "preregistered.crosslink.leakage.near_limb_mu_max must lie in "
                "(0, 1): it selects the near-limb band that stands proxy for "
                "far-side viewing conditions (mitigation 2)")
        if lk["decides"]:
            raise ValueError(
                "preregistered.crosslink.leakage.decides must be false.  The "
                "pre-registered gate was stated on detection counts and its "
                "verdict is settled; re-scoring a different quantity against "
                "gate_max_sigma would be a second bite at a pre-registered "
                "criterion (conventions section 9).  It is a selection effect "
                "for W9, exactly as W5's event-longitude table is.")
        if not 8 <= int(lk["lon_bins"]) <= 360:
            raise ValueError(
                "preregistered.crosslink.leakage.lon_bins must lie in 8..360")

        # ---- the drift systematic ----
        dm = xl["drift_mu"]
        if dm["compares_spot_vs_plage"]:
            raise ValueError(
                "preregistered.crosslink.drift_mu.compares_spot_vs_plage must "
                "be false (PI decision Q4, 2026-12-16).  The mu-dependent "
                "systematic W5 measured is TEN TIMES the allen-howard "
                "separation at the equator, so W6 removes the systematic and "
                "W10 makes the comparison, where the mechanism discriminator "
                "lives.")
        if dm["publishes_rotation_rate"]:
            raise ValueError(
                "preregistered.crosslink.drift_mu.publishes_rotation_rate "
                "must be false.  W5 published none and W6 publishes none; a "
                "measured rate is an OUTPUT and must never become a predictor "
                "(hard rules 7 and 15).")
        if dm["estimator"] != "median":
            raise ValueError(
                "preregistered.crosslink.drift_mu.estimator must be 'median'. "
                "Inverse-variance weighting by a formal OLS error on short "
                "fits manufactures false precision -- defect D28, found in "
                "exactly this profile.")
        mb = [float(x) for x in dm["mu_bins"]]
        if sorted(mb) != mb or len(set(mb)) != len(mb):
            raise ValueError(
                "preregistered.crosslink.drift_mu.mu_bins must be sorted and "
                "unique")
        if not (mb[0] >= 0.0 and mb[-1] <= 1.0):
            raise ValueError(
                "preregistered.crosslink.drift_mu.mu_bins must lie in [0, 1]; "
                "mu is a cosine, not an angle")

    # ------------------------------------------------ W3 pre-registration
    if p.eps_unit_at_mu != 1.0:
        raise ValueError(
            "preregistered.eps_unit_at_mu must be 1.0.  Normalising epsilon at "
            "disk centre is what makes threshold_ladder transfer verbatim onto "
            "the conditioned contrast; any other value silently re-registers "
            "the pre-registered thresholds"
        )
    if p.clv_extrapolation != "flat":
        raise ValueError(
            "preregistered.clv_extrapolation must be 'flat': the CLV fit is "
            "never extrapolated below the fit-domain edge.  Measured while "
            "planning, the worst-viewed longitude sits at mu ~ 0.012 in 2011Q1, "
            "where a fitted curve would be extrapolated across a factor of 1.7"
        )
    if not 0.0 < p.gate_max_sigma <= 3.0:
        raise ValueError(
            f"preregistered.gate_max_sigma={p.gate_max_sigma} must lie in "
            "(0, 3].  It is the project's kill criterion in Poisson sigma; a "
            "value above 3 would pass a systematic able to manufacture the "
            "very detection W9 is built to test"
        )
    if not 0.0 <= p.mu_floor_robustness < 1.0:
        raise ValueError("preregistered.mu_floor_robustness must lie in [0, 1)")
    sa = p.second_attempt
    if sa:
        need = {"model", "quantiles", "split_sample", "injection",
                "signal_recovery_min", "verdict"}
        missing = need - set(sa)
        if missing:
            raise ValueError(
                f"preregistered.second_attempt is missing {sorted(missing)}")
        if sa["model"] != "aft_per_quantile":
            raise ValueError(
                f"preregistered.second_attempt.model={sa['model']!r}: only "
                f"'aft_per_quantile' is pre-registered.  Full quantile mapping "
                f"would equalise the pixel distribution at every mu and so "
                f"pass the gate by construction.")
        q = list(sa["quantiles"])
        if len(q) < 4 or any(b <= a for a, b in zip(q, q[1:])) or q[0] <= 0 or q[-1] >= 100:
            raise ValueError(
                f"preregistered.second_attempt.quantiles must be strictly "
                f"increasing inside (0, 100), got {q}")
        r = float(sa["signal_recovery_min"])
        if not 0.0 < r <= 1.0:
            raise ValueError(
                f"preregistered.second_attempt.signal_recovery_min={r} must be "
                f"in (0, 1]")
        inj = sa["injection"]
        for k in ("lon_deg", "sigma_lon_deg", "sigma_lat_deg", "amplitude"):
            if k not in inj:
                raise ValueError(f"second_attempt.injection is missing {k!r}")
        if not 0.0 < float(inj["amplitude"]) < 5.0:
            raise ValueError("second_attempt.injection.amplitude out of range")

    if p.winner_rule not in ("mu", "rho"):
        raise ValueError(
            f"preregistered.winner_rule={p.winner_rule!r} must be 'mu' or "
            "'rho'; those are the two candidate rules geometry/emission.py "
            "computes"
        )
