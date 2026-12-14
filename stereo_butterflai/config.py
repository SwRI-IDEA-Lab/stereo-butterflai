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
from typing import Any

import yaml

__all__ = ["Config", "load_config", "config_hash", "repo_root", "CONFIG_PATH"]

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
    rotation_laws: tuple[str, ...]
    reference_rotation: str
    rotation_frame: str


@dataclass(frozen=True)
class Config:
    project: str
    config_version: int
    era: dict[str, Era]
    archive: dict[str, Any]
    grid: dict[str, Any]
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
    """Stable SHA-256 over the config, insensitive to key order and formatting."""
    blob = json.dumps(_canonical(raw), separators=(",", ":"), sort_keys=True)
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
        grid=raw["grid"],
        storage=raw["storage"],
        paths={k: Path(v) for k, v in raw["paths"].items()},
        references={k: Path(v) for k, v in raw["references"].items()},
        resources=Resources(**raw["resources"]),
        preregistered=Preregistered(
            threshold_ladder=tuple(pre["threshold_ladder"]),
            min_area_deg2=tuple(pre["min_area_deg2"]),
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
    p = cfg.preregistered
    if p.reference_rotation not in p.rotation_laws:
        raise ValueError("preregistered.reference_rotation is not in rotation_laws")
    if len(p.rotation_laws) < 3:
        raise ValueError("at least 3 rotation laws are required for the W5 sensitivity report")
