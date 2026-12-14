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
           "CONFIG_PATH", "INGEST_SECTIONS", "GEOMETRY_SECTIONS"]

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


@dataclass(frozen=True)
class Config:
    project: str
    config_version: int
    era: dict[str, Era]
    archive: dict[str, Any]
    harvest: dict[str, Any]
    grid: dict[str, Any]
    geometry: dict[str, Any]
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
INGEST_SECTIONS = ("archive", "grid", "preregistered")

#: Config sections the W2 geometry products actually depend on.
GEOMETRY_SECTIONS = ("geometry", "grid")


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

    Raises on an unknown section name: a silent typo here would widen the
    ledger's idea of "done" to everything, which is the failure this guards.
    """
    missing = [s for s in sections if s not in raw]
    if missing:
        raise KeyError(f"config has no section(s) {missing}; known: {sorted(raw)}")
    sub = {s: raw[s] for s in sections}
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
        ),
        raw=raw,
    )

    _validate(cfg)
    _CACHE[p] = cfg
    return cfg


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
    if not 0 < r.max_workers <= 64 * 2 // 3:
        raise ValueError(
            f"resources.max_workers={r.max_workers} breaches the shared-machine "
            "cap of 2/3 of the cores"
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
