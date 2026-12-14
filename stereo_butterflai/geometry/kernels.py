"""The SPICE kernel mirror: fetch it, verify it, load it, prove it covers us.

WHY A LOCAL MIRROR AT ALL.  The W2 products must be buildable offline and
reproducible years later under a DOI (W7).  A build that reaches out to a web
service can stall an unattended overnight run and cannot be reproduced once
the service changes, so the kernels are mirrored once, verified by exact size
and SHA-256, and never fetched again.  JPL Horizons is the independent
cross-check and lives in ``verify_w2.py``, outside the build path entirely.

WHAT SPICE IS AND IS NOT ALLOWED TO DO HERE.  SPICE supplies a POSITION
VECTOR.  It does NOT supply Carrington longitude: ``heliospheric.tf`` defines
HCI and HEEQ but no Carrington frame, and SPICE's ``IAU_SUN`` is a different
convention (W = 84.176 + 14.1844 deg/day about a different zero).  Carrington
comes from sunpy, in one place, so that a SPICE-vs-Horizons disagreement is a
statement about where the spacecraft was and not about what Carrington means.
See :mod:`stereo_butterflai.geometry.ephemeris`.

COVERAGE IS ASSERTED, NOT ASSUMED.  The definitive-ephemeris files each cover
a span and the spans are not documented in the file names.  :func:`coverage`
reads the actual SPK windows and :func:`check_coverage` refuses to let any
ephemeris be computed until the union is shown to span the harvest window
continuously -- a gap would otherwise surface as a SPICE error thousands of
frames into an unattended run, or worse, not at all.
"""

from __future__ import annotations

import contextlib
import datetime as dt
from pathlib import Path
from typing import Any, Iterator

from ..config import load_config
from ..provenance import file_sha256

__all__ = ["kernel_dir", "kernel_rows", "local_path", "missing", "fetch",
           "verify", "furnsh", "coverage", "check_coverage", "NAIF_SUN"]

#: NAIF id of the Sun, the observer every position here is relative to.
NAIF_SUN = 10


def kernel_dir() -> Path:
    """Where the mirror lives.  Under ``data/``, so on /d0 and gitignored."""
    return load_config().path("data_root") / "spice"


def kernel_rows() -> list[dict[str, Any]]:
    """The pinned kernel set: served path, url, local path, exact size."""
    cfg = load_config()
    root = cfg.geometry["kernel_root"].rstrip("/") + "/"
    out = []
    for k in cfg.geometry["kernels"]:
        rel = str(k["path"])
        out.append({
            "name": rel,
            "url": root + rel,
            "path": kernel_dir() / rel,
            "bytes": int(k["bytes"]),
        })
    return out


def local_path(name: str) -> Path:
    return kernel_dir() / name


def missing() -> list[dict[str, Any]]:
    """Kernels not yet present at exactly their expected size.

    "Done" is a property of the filesystem, not of a state file -- the same
    rule the FITS mirror uses, and what makes this stage restartable after a
    hard kill with no bookkeeping at all.
    """
    out = []
    for row in kernel_rows():
        p: Path = row["path"]
        try:
            if p.stat().st_size == row["bytes"]:
                continue
        except FileNotFoundError:
            pass
        out.append(row)
    return out


def fetch(rows: list[dict[str, Any]] | None = None, *,
          session: Any = None,
          on_result: Any = None,
          should_stop: Any = None) -> list[Any]:
    """Download the kernels that are not already complete.

    Reuses the FITS mirror's downloader -- ``.part`` file, HTTP Range resume,
    atomic rename only once the byte count matches exactly -- with a per-file
    expected size instead of the archive's single constant.  Serial on
    purpose: this is ~67 MB over a public NASA host and there is nothing to
    gain by opening four connections to it.
    """
    from ..harvest.mirror import fetch_one

    rows = rows if rows is not None else missing()
    results = []
    for row in rows:
        if should_stop is not None and should_stop():
            break
        row["path"].parent.mkdir(parents=True, exist_ok=True)
        res = fetch_one(row["url"], row["path"], session=session, expect=row["bytes"])
        results.append(res)
        if on_result is not None:
            on_result(res)
    return results


def verify(on_result: Any = None) -> dict[str, str]:
    """Re-hash every mirrored kernel.  Returns ``{name: sha256}`` for good ones."""
    good: dict[str, str] = {}
    for row in kernel_rows():
        p: Path = row["path"]
        size = p.stat().st_size if p.exists() else -1
        if size != row["bytes"]:
            if on_result is not None:
                on_result(row["name"], False, f"size {size} != {row['bytes']}")
            continue
        good[row["name"]] = file_sha256(p)
        if on_result is not None:
            on_result(row["name"], True, good[row["name"]])
    return good


@contextlib.contextmanager
def furnsh(rows: list[dict[str, Any]] | None = None) -> Iterator[Any]:
    """Load the kernel pool, yield ``spiceypy``, and unload on the way out.

    ``kclear`` on exit matters more than it looks: SPICE's pool is process
    global, so a test that loaded a fixture set and a pipeline that loaded the
    real one would otherwise silently share state.
    """
    import spiceypy

    rows = rows if rows is not None else kernel_rows()
    absent = [r["name"] for r in rows if not r["path"].exists()]
    if absent:
        raise FileNotFoundError(
            f"{len(absent)} SPICE kernel(s) are not mirrored, starting with "
            f"{absent[0]}.  Run: python pipelines/fetch_kernels.py"
        )
    for r in rows:
        spiceypy.furnsh(str(r["path"]))
    try:
        yield spiceypy
    finally:
        spiceypy.kclear()


def coverage(spice: Any, naif_id: int) -> list[tuple[float, float]]:
    """Merged SPK coverage windows for ``naif_id``, as (et0, et1) seconds.

    Windows from every mirrored SPK that mentions the body are unioned, then
    merged across joins so that two files meeting exactly at an epoch read as
    one continuous span rather than two.
    """
    spans: list[tuple[float, float]] = []
    for row in kernel_rows():
        if not str(row["name"]).endswith(".bsp"):
            continue
        cell = spice.cell_double(2000)
        try:
            spice.spkcov(str(row["path"]), int(naif_id), cell)
        except Exception:                      # noqa: BLE001 - body not in this file
            continue
        for i in range(spice.wncard(cell)):
            spans.append(tuple(spice.wnfetd(cell, i)))      # type: ignore[arg-type]
    if not spans:
        return []
    spans.sort()
    merged = [list(spans[0])]
    for a, b in spans[1:]:
        if a <= merged[-1][1] + 1e-3:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    return [(a, b) for a, b in merged]


def check_coverage(spice: Any, naif_id: int, start: dt.datetime,
                   end: dt.datetime) -> tuple[bool, str]:
    """Does one merged window span ``start`` .. ``end``?  Returns (ok, message).

    Not an assertion, because one legitimate answer is "no, and that is a
    fact about the mission": STEREO-B was lost 2014-10-01, inside the harvest
    window, so its ephemeris genuinely stops. The caller decides whether a
    short span is a defect or the end of a spacecraft.
    """
    et0 = spice.str2et(start.strftime("%Y-%m-%dT%H:%M:%S"))
    et1 = spice.str2et(end.strftime("%Y-%m-%dT%H:%M:%S"))
    spans = coverage(spice, naif_id)
    if not spans:
        return False, "no SPK coverage at all"
    for a, b in spans:
        if a <= et0 and b >= et1:
            return True, f"covered by one window, {len(spans)} window(s) total"
    lo = spice.et2utc(spans[0][0], "ISOC", 0)
    hi = spice.et2utc(spans[-1][1], "ISOC", 0)
    return False, (f"{len(spans)} window(s) spanning {lo} .. {hi}; "
                   f"no single window covers the requested range")
