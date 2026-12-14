"""Run manifests: what produced a file, from what, with which config.

This repo has no CI, no DVC and no Makefile.  A sidecar JSON beside every
product is the cheap substitute, and W7/W8's requirement to report everything
across a threshold ladder makes it non-optional -- a figure whose manifest does
not name its threshold is not evidence.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import platform
import subprocess
import sys
from pathlib import Path
from typing import Any, Iterable

from .config import (GEOMETRY_SECTIONS, INGEST_SECTIONS, config_hash, load_config,
                     repo_root, section_hash)

__all__ = ["file_sha256", "git_state", "build_manifest", "write_manifest", "read_manifest"]


def file_sha256(path: str | Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(chunk), b""):
            h.update(blk)
    return h.hexdigest()


def git_state() -> dict[str, Any]:
    """Current commit and whether the tree is dirty.

    A dirty tree is recorded, not refused -- but a released product built from
    one should be regarded as unreproducible.
    """
    def run(*args: str) -> str | None:
        try:
            return subprocess.run(
                ["git", *args], cwd=repo_root(), capture_output=True,
                text=True, check=True, timeout=30,
            ).stdout.strip()
        except Exception:
            return None

    status = run("status", "--porcelain")
    return {
        "commit": run("rev-parse", "HEAD"),
        "branch": run("rev-parse", "--abbrev-ref", "HEAD"),
        "dirty": bool(status) if status is not None else None,
    }


def build_manifest(
    *,
    step: str,
    outputs: Iterable[str | Path] = (),
    inputs: Iterable[str | Path] = (),
    params: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Assemble a manifest dict.  ``step`` is the workstream, e.g. ``"W1"``."""
    cfg = load_config()
    return {
        "step": step,
        "created_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "config_hash": config_hash(cfg.raw),
        # Both hashes, deliberately.  The whole-file hash is the provenance
        # record -- "what was the entire config".  The section hashes answer
        # the narrower question a resumable stage actually needs -- "is this
        # work still valid" -- so an unrelated config edit in a later
        # workstream cannot declare a finished product stale.  See
        # config.section_hash.
        "section_hashes": {
            "ingest": section_hash(cfg.raw, INGEST_SECTIONS),
            "geometry": section_hash(cfg.raw, GEOMETRY_SECTIONS),
        },
        "config_version": cfg.config_version,
        "preregistered": {
            "threshold_ladder": list(cfg.preregistered.threshold_ladder),
            "min_area_deg2": list(cfg.preregistered.min_area_deg2),
            "rotation_laws": list(cfg.preregistered.rotation_laws),
            "reference_rotation": cfg.preregistered.reference_rotation,
        },
        "git": git_state(),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "params": params or {},
        "inputs": [
            {"path": str(p), "sha256": file_sha256(p)}
            for p in inputs if Path(p).is_file()
        ],
        "outputs": [str(p) for p in outputs],
    }


def write_manifest(path: str | Path, manifest: dict[str, Any]) -> Path:
    """Write ``manifest`` as JSON.  Convention: ``<product>.manifest.json``."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    return path


def read_manifest(path: str | Path) -> dict[str, Any]:
    return json.loads(Path(path).read_text())
