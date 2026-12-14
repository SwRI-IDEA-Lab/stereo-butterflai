"""Durable resume state: the ledger, shared by every stage that can be killed.

THE GUARANTEE IS RESTARTABILITY, NOT DETACHMENT (docs/conventions.md section 4).
Detaching means a disconnect costs nothing; resuming from durable on-disk state
means even a hard kill costs nothing but the item in flight.  This module is
the second property, and it is deliberately boring: one fsync'd JSON line per
completed item, appended, never rewritten.

It began inside ``harvest/ingest.py`` for W1's FITS -> cube ingest and is here
because W2's geometry cube and seam measurement resume exactly the same way.
A second copy of a resume mechanism is a second place for "already done" to
mean something slightly different -- which is precisely the defect W1 found
(see the W1 report, section 4, "a third defect, found while fixing the
second"): a surviving ledger let the pipeline skip all 2928 frames and rebuild
the manifest from statistics computed under different constants, and nothing
raised.

WHAT "DONE" MEANS, AND WHY IT CARRIES A HASH.  A ledger row is only a
completed item if it was written under the same ``work_hash`` the caller is
running under -- the :func:`stereo_butterflai.config.section_hash` of the
config sections that stage actually depends on.  Work measured under different
constants is not the same work.  Keying on the *sections* rather than the
whole config is what stops an unrelated config edit three workstreams later
from declaring a finished product stale; see ``section_hash``'s docstring.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

__all__ = ["read_ledger", "append_ledger", "ledger_hash_of"]


def ledger_hash_of(row: dict[str, Any]) -> str:
    """The work hash a ledger row was written under.

    ``work_hash`` is the current field.  ``config_hash`` is W1's name for the
    same idea and is still read, so a ledger written before the section-hash
    split is understood rather than silently treated as hash-less.
    """
    return str(row.get("work_hash", row.get("config_hash", "")))


def read_ledger(path: str | Path,
                work_hash: str | None = None) -> dict[str, dict[str, Any]]:
    """Completed items, keyed by ``row["path"]``.  A torn last line is ignored.

    If ``work_hash`` is given, rows written under a *different* hash are not
    returned, so those items are redone.  Rows with ``ok`` false are never
    returned: a failure is a record, not a completion.
    """
    out: dict[str, dict[str, Any]] = {}
    p = Path(path)
    if not p.exists():
        return out
    for line in p.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            row = json.loads(line)
        except json.JSONDecodeError:
            continue                                 # torn final write; redo it
        if not row.get("ok"):
            continue
        if work_hash is not None and ledger_hash_of(row) != work_hash:
            continue
        out[row["path"]] = row
    return out


def append_ledger(path: str | Path, row: dict[str, Any]) -> None:
    """Append one row and fsync it.  The ledger is the resume point.

    The fsync is the whole point: without it a power loss or a hard kill can
    leave the cube chunk written and the ledger line not, and the item would
    be silently skipped on resume.
    """
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "a") as fh:
        fh.write(json.dumps(row, default=str) + "\n")
        fh.flush()
        os.fsync(fh.fileno())
