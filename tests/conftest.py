"""Shared fixtures.

The suite runs SINGLE-PROCESS by design: this is a shared machine, and running
the tests must never compete with someone else's job.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

FIXTURES = Path(__file__).parent / "fixtures"
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "pipelines"))


@pytest.fixture(scope="session")
def synthetic():
    """The synthetic cube, regenerated from the seed (frames, truth, lineage)."""
    from make_fixtures import build
    frames, truth, edges = build()
    return frames, truth, edges


@pytest.fixture(scope="session")
def synthetic_manifest():
    return json.loads((FIXTURES / "synthetic" / "manifest.json").read_text())


@pytest.fixture(scope="session")
def real_frames():
    """The three real frames at 1 deg/px, plus their metadata."""
    z = np.load(FIXTURES / "real" / "frames_1deg.npz", allow_pickle=False)
    meta = json.loads((FIXTURES / "real" / "frames_1deg.json").read_text())
    return z, meta


@pytest.fixture(scope="session")
def real_headers():
    """Verbatim primary headers of the three real frames, parsed."""
    from astropy.io import fits
    out = {}
    for p in sorted((FIXTURES / "real").glob("*.hdr")):
        out[p.stem] = fits.Header.fromstring(p.read_bytes().decode("ascii"))
    return out


@pytest.fixture(scope="session")
def kmas():
    import pandas as pd
    return pd.read_csv(FIXTURES / "kmas_2012.csv")
