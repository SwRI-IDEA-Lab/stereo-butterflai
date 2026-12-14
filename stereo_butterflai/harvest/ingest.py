"""Native FITS -> the 0.4 deg/px working cube, in parallel and resumable.

Per frame: read (never the WCS -- defect D1), compute the QC statistics on the
native array, reduce with the documented edge rule, count coverage, and write
the frame into its own Zarr chunk.  One chunk per frame is what makes this
parallel at all: concurrent writes to independent chunks are safe in Zarr and
are not in HDF5 (W0 section 1).

RESUMPTION COMES FROM A DURABLE LEDGER, NOT FROM MEMORY.  Every completed frame
appends one fsync'd JSON line to ``.ingest_done.jsonl``.  A restart skips those
frames and redoes everything else, so a half-written chunk is simply rewritten
-- the frame was never in the ledger.  The frame-manifest parquet is assembled
from the ledger at the end, which means the manifest cannot claim a frame the
cube does not hold.

Ingest is cheap: 0.22 s to read and 0.07 s to reduce one frame, so the whole
2928-frame harvest is a few minutes.  The two hours are all download.
"""

from __future__ import annotations

import datetime as dt
import json
import multiprocessing as mp
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Callable, Iterable

import pandas as pd

from .. import reduce as _reduce, resources
from ..runstate import append_ledger, read_ledger
from ..io import fits_map, naming, store
from . import qc

__all__ = ["LEDGER_NAME", "ingest_frame", "read_ledger", "append_ledger",
           "ingest", "assemble_manifest", "cube_mismatch"]

LEDGER_NAME = ".ingest_done.jsonl"


def _init_worker() -> None:
    resources.apply_thread_limits(1)


def cube_mismatch(cube: str | Path, n_frames: int) -> str | None:
    """Why ``cube`` cannot take ``n_frames``, or ``None`` if it can.

    A cube's time axis is fixed at creation, and ``frame_index`` is a position
    along it.  So ingesting a different number of frames into an existing cube
    would not fail -- it would silently shift every frame's index relative to
    its timestamp, which is the exact class of silent corruption W1 exists to
    prevent.  Hence an explicit refusal with the command to recover.
    """
    cube = Path(cube)
    if not cube.exists():
        return None
    existing = int(store.open_cube(cube).sizes["time"])
    if existing == n_frames:
        return None
    return (f"{cube} holds {existing} frames but {n_frames} are now mirrored. "
            "A cube's time axis is fixed at creation, so ingesting into it "
            "would silently misalign every frame_index against its timestamp.")


def ingest_frame(task: dict[str, Any]) -> dict[str, Any]:
    """Ingest one frame.  Runs in a worker process; returns its manifest row.

    Never raises: a failure comes back as a row with ``ok=False`` and an error,
    so one bad file cannot take down a 2928-frame run.
    """
    path = Path(task["path"])
    try:
        local_bytes = path.stat().st_size
        native, header = fits_map.read_native(path)
        working = _reduce.to_working(native)
        coverage = _reduce.coverage_count(native)
        stats = qc.frame_stats(native, working, coverage)

        t_obs = pd.Timestamp(task["t_obs"]).to_pydatetime()
        flags = qc.qc_flags(
            t_obs=t_obs, header=header, stats=stats, era=task["era"],
            local_bytes=local_bytes, duplicate=bool(task["duplicate"]),
        )
        store.write_frame(task["cube"], int(task["frame_index"]),
                          working, valid=~pd.isna(working), coverage=coverage)

        row = {
            "ok": True,
            "path": path.name,
            "url": task["url"],
            "t_obs": task["t_obs"],
            "wavelength": int(task["wavelength"]),
            "bytes": local_bytes,
            "sha256": task.get("sha256", ""),
            "header_date": str(header.get("DATE", "")).strip(),
            "qc_flags": flags,
            "frame_index": int(task["frame_index"]),
            "era": task["era"],
            "remote_bytes": task.get("remote_bytes"),
            "last_modified": task.get("last_modified", ""),
            "retrieved_utc": dt.datetime.fromtimestamp(
                path.stat().st_mtime, dt.timezone.utc).isoformat(timespec="seconds"),
            "wcs_is_known_bad": bool(fits_map.wcs_is_known_bad(header)),
            "has_date_obs": "DATE-OBS" in header,
            # Which config sections produced these statistics.  A row written
            # under a different one is not a completed frame, because the
            # numbers in it answer a different question -- see read_ledger.
            "work_hash": task.get("work_hash", ""),
            **stats,
        }
        return row
    except Exception as exc:                        # noqa: BLE001 - reported, not raised
        return {"ok": False, "path": path.name, "frame_index": task.get("frame_index"),
                "t_obs": task.get("t_obs"), "error": f"{type(exc).__name__}: {exc}"}


# ---------------------------------------------------------------- the ledger
#
# read_ledger / append_ledger now live in stereo_butterflai.runstate, because
# W2's geometry cube and seam measurement resume the same way and a second
# copy of a resume mechanism is a second place for "already done" to drift.
# They are re-exported here so every existing caller and test is unchanged.


# ----------------------------------------------------------------- the driver

def ingest_work_hash() -> str:
    """The hash the ingest ledger is keyed on.  ONE definition, deliberately.

    The sections the ingest ACTUALLY reads, not the whole config: adding an
    unrelated block elsewhere must not declare 2928 ingested frames stale.
    See ``config.section_hash``.

    This exists as a function because the writer (``build_tasks``) and the
    reader (``assemble_manifest``'s caller) MUST agree, and when they each
    chose a hash independently they silently disagreed: the ingest rewrote
    every frame and then produced an EMPTY frame manifest, because the rows
    were written under the section hash and read back under the whole-file
    hash.  Nothing failed; the manifest was just empty.  One definition, so
    the two cannot drift apart again.
    """
    from ..config import INGEST_SECTIONS, load_config, section_hash
    return section_hash(load_config().raw, INGEST_SECTIONS)


def build_tasks(frames: pd.DataFrame, raw_dir: str | Path, cube: str | Path,
                sha_by_name: dict[str, str] | None = None) -> list[dict[str, Any]]:
    """One task per frame, carrying its cube index.

    ``frame_index`` is the position in the SAME sorted order the cube's ``time``
    coordinate was built from, which is what keeps row and timestamp in step.
    """
    from .index import assign_era

    chash = ingest_work_hash()
    f = frames.sort_values("t_obs").reset_index(drop=True)
    dup = f["t_obs"].duplicated(keep=False)
    era = assign_era(f["t_obs"])
    sha_by_name = sha_by_name or {}
    raw_dir = Path(raw_dir)
    return [
        {
            "path": str(raw_dir / r["name"]),
            "url": r["url"],
            "t_obs": pd.Timestamp(r["t_obs"]).isoformat(),
            "wavelength": int(r["wavelength"]),
            "era": era.iloc[i],
            "duplicate": bool(dup.iloc[i]),
            "frame_index": i,
            "cube": str(cube),
            "sha256": sha_by_name.get(r["name"], ""),
            "remote_bytes": r.get("remote_bytes"),
            "last_modified": r.get("last_modified", ""),
            "work_hash": chash,
        }
        for i, r in f.iterrows()
    ]


def ingest(tasks: Iterable[dict[str, Any]], ledger: str | Path, *,
           workers: int | None = None,
           on_result: Callable[[dict[str, Any]], None] | None = None,
           should_stop: Callable[[], bool] | None = None) -> dict[str, int]:
    """Run the tasks that are not already in the ledger.  Returns counts.

    "Already in the ledger" means a row written under the SAME config hash as
    the tasks carry; a config change therefore re-ingests rather than mixing
    statistics computed under two different sets of constants.
    """
    tasks = list(tasks)
    chash = tasks[0].get("work_hash") if tasks else None
    done = read_ledger(ledger, chash)
    todo = [t for t in tasks if Path(t["path"]).name not in done]
    counts = {"done": 0, "failed": 0, "skipped": len(done)}
    if not todo:
        return counts

    nproc = resources.worker_count(workers or 8)
    # "forkserver", not the default fork: this process may hold live threads
    # (requests pools, zarr), and forking a multi-threaded process can deadlock
    # the child on a lock that was held at fork time by a thread that does not
    # exist in it.  A 2928-frame run is exactly long enough to find that out.
    ctx = mp.get_context("forkserver")
    # Set the thread caps in THIS process before the children are made, so they
    # inherit them: a late os.environ change cannot retract threads a BLAS has
    # already started.
    resources.apply_thread_limits(1)
    with ProcessPoolExecutor(max_workers=nproc, initializer=_init_worker,
                             mp_context=ctx) as pool:
        futures = {pool.submit(ingest_frame, t): t for t in todo}
        for fut in as_completed(futures):
            row = fut.result()
            if row.get("ok"):
                append_ledger(ledger, row)
                counts["done"] += 1
            else:
                counts["failed"] += 1
            if on_result:
                on_result(row)
            if should_stop and should_stop():
                for f2 in futures:
                    f2.cancel()
                break
    return counts


#: Sentinel for ``assemble_manifest``'s default: use the ingest's own hash.
#: Distinct from ``None``, which means "do not filter at all".
AUTO_HASH = "auto"


def assemble_manifest(ledger: str | Path,
                      work_hash: str | None = AUTO_HASH) -> pd.DataFrame:
    """Build the frame manifest from the ledger, in cube order.

    Every column of :data:`stereo_butterflai.io.naming.FRAME_MANIFEST_COLUMNS`
    is present; the check is enforced by ``io.tables.write_table``.

    ``work_hash`` DEFAULTS to :func:`ingest_work_hash` -- the same hash
    :func:`build_tasks` writes -- so a caller gets the right answer by saying
    nothing.  This default is the real guard, not a convenience: when the
    caller chose its own hash it chose the WRONG one (the whole-file hash
    against section-hashed rows), every row was discarded as stale, and the
    ingest wrote an EMPTY frame manifest while reporting 2928 done, 0 failed.
    Nothing raised.  A caller that cannot pass a hash cannot pass a wrong one.

    Pass ``None`` to disable filtering, or an explicit hash to demand one.
    """
    if work_hash == AUTO_HASH:
        work_hash = ingest_work_hash()
    rows = list(read_ledger(ledger, work_hash).values())
    if not rows:
        return pd.DataFrame(columns=list(naming.FRAME_MANIFEST_COLUMNS))
    df = pd.DataFrame(rows).sort_values("frame_index", ignore_index=True)
    df["t_obs"] = pd.to_datetime(df["t_obs"], utc=True)
    extra = [c for c in df.columns
             if c not in naming.FRAME_MANIFEST_COLUMNS and c != "ok"]
    return df[list(naming.FRAME_MANIFEST_COLUMNS) + extra]
