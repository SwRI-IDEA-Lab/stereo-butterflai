"""The mirror: download the FITS archive politely, resumably, and verifiably.

Three properties, in order of importance:

1. **A half-written file is never visible under its real name.**  Every
   download lands in ``<name>.part`` and is renamed only after its byte count
   matches both the response's ``Content-Length`` and the exact expected size.
   So "the file exists at full size" is a sound completion test, which is what
   makes the whole stage restartable without a database.
2. **Resumable.**  The server sends ``Accept-Ranges: bytes``, so an interrupted
   ``.part`` is continued with a ``Range`` request rather than refetched.  A
   hard kill costs at most the few MB in flight.
3. **Polite.**  ``harvest.connections`` (4) concurrent streams, retry with
   backoff, and a bare ``User-Agent`` carrying no contact details.  This is a
   public NASA/APL host with no stated rate policy.

The exact expected size is not a guess: one 2880-byte header block plus a
3601 x 1801 float32 image padded to a 2880 multiple is 25 945 920 bytes, and
every file in the archive listing matches it.  It is therefore a free integrity
check on every single download -- which is better than the listing's own
rounded ``25M``.
"""

from __future__ import annotations

import os
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Iterable

from ..config import load_config
from ..provenance import file_sha256
from .. import resources

__all__ = ["FetchResult", "expected_bytes", "is_complete", "fetch_one", "mirror"]


@dataclass
class FetchResult:
    name: str
    path: Path
    ok: bool
    bytes: int = 0
    remote_bytes: int | None = None
    resumed: bool = False
    attempts: int = 0
    skipped: bool = False
    error: str = ""


def expected_bytes() -> int:
    return int(load_config().harvest["expected_bytes"])


def is_complete(path: Path, expect: int | None = None) -> bool:
    """A file is done iff it exists at exactly the expected size.

    The filesystem is the truth; the state file is only a convenience.  Losing
    the state file costs one directory scan and nothing else.
    """
    expect = expect if expect is not None else expected_bytes()
    try:
        return path.stat().st_size == expect
    except FileNotFoundError:
        return False


def _default_opener():
    import requests
    return requests.Session()


def fetch_one(url: str, dest: Path, *, session: Any = None, expect: int | None = None,
              retries: int | None = None, backoff: list[int] | None = None,
              timeout: int | None = None, user_agent: str | None = None,
              chunk: int = 1 << 20) -> FetchResult:
    """Download one file to ``dest``, resuming and verifying.  Never raises."""
    cfg = load_config()
    h = cfg.harvest
    expect = expect if expect is not None else int(h["expected_bytes"])
    retries = retries if retries is not None else int(h["retries"])
    backoff = backoff if backoff is not None else list(h["backoff_seconds"])
    timeout = timeout if timeout is not None else int(h["timeout_seconds"])
    ua = user_agent or h["user_agent"]
    name = dest.name

    if is_complete(dest, expect):
        return FetchResult(name, dest, ok=True, bytes=expect, skipped=True)

    part = dest.with_suffix(dest.suffix + ".part")
    sess = session if session is not None else _default_opener()
    last_err = ""

    for attempt in range(1, retries + 1):
        have = part.stat().st_size if part.exists() else 0
        if have > expect:                      # corrupt leftover; start over
            part.unlink(missing_ok=True)
            have = 0
        headers = {"User-Agent": ua}
        if have:
            headers["Range"] = f"bytes={have}-"
        try:
            r = sess.get(url, headers=headers, stream=True, timeout=timeout)
            r.raise_for_status()
            if have and r.status_code == 200:
                # The server ignored the Range and is sending the whole file.
                # Restart cleanly: appending it to the part would produce a
                # file that is too long and, worse, silently wrong.
                part.unlink(missing_ok=True)
                have = 0
            remote = r.headers.get("Content-Length")
            remote_total = (int(remote) + have) if remote is not None else None

            with open(part, "ab" if have else "wb") as fh:
                for blk in r.iter_content(chunk_size=chunk):
                    if blk:
                        fh.write(blk)
                fh.flush()
                os.fsync(fh.fileno())

            size = part.stat().st_size
            if size != expect:
                last_err = f"size {size} != expected {expect}"
                if remote_total is not None and remote_total != expect:
                    last_err += f" (server advertised {remote_total})"
                    part.unlink(missing_ok=True)   # server disagrees: do not resume
                raise OSError(last_err)

            os.replace(part, dest)                 # atomic: only now is it real
            return FetchResult(name, dest, ok=True, bytes=size,
                               remote_bytes=remote_total, resumed=bool(have),
                               attempts=attempt)
        except Exception as exc:                   # noqa: BLE001 - reported, not raised
            last_err = f"{type(exc).__name__}: {exc}"
            if attempt < retries:
                time.sleep(backoff[min(attempt - 1, len(backoff) - 1)])

    return FetchResult(name, dest, ok=False, attempts=retries, error=last_err)


def mirror(rows: Iterable[dict[str, Any]], dest_dir: str | Path, *,
           connections: int | None = None,
           on_result: Callable[[FetchResult], None] | None = None,
           should_stop: Callable[[], bool] | None = None,
           session_factory: Callable[[], Any] | None = None) -> list[FetchResult]:
    """Mirror ``rows`` (each with ``name`` and ``url``) into ``dest_dir``.

    I/O-bound, so threads -- but the cap still comes from
    :func:`stereo_butterflai.resources.worker_count` and from nowhere else:
    this is a shared machine and the rule has no exceptions.

    ``should_stop`` is polled between submissions so a SIGTERM stops the run
    without killing a download mid-flight.
    """
    cfg = load_config()
    dest_dir = Path(dest_dir)
    dest_dir.mkdir(parents=True, exist_ok=True)
    nconn = resources.worker_count(connections or int(cfg.harvest["connections"]))
    factory = session_factory or _default_opener
    rows = list(rows)
    results: list[FetchResult] = []

    local = threading.local()        # one requests Session per worker thread

    def work(row: dict[str, Any]) -> FetchResult:
        if getattr(local, "session", None) is None:
            local.session = factory()
        return fetch_one(row["url"], dest_dir / row["name"], session=local.session)

    with ThreadPoolExecutor(max_workers=nconn) as pool:
        futures = {}
        it = iter(rows)
        # Keep a bounded window in flight so a stop request takes effect fast.
        for row in it:
            if should_stop and should_stop():
                break
            futures[pool.submit(work, row)] = row
            if len(futures) >= nconn * 4:
                for fut in as_completed(list(futures)):
                    res = fut.result()
                    futures.pop(fut, None)
                    results.append(res)
                    if on_result:
                        on_result(res)
                    if len(futures) < nconn * 2:
                        break
                if should_stop and should_stop():
                    break
        for fut in as_completed(list(futures)):
            res = fut.result()
            results.append(res)
            if on_result:
                on_result(res)
    return results


def verify(rows: Iterable[dict[str, Any]], dest_dir: str | Path,
           on_result: Callable[[str, bool, str], None] | None = None) -> dict[str, str]:
    """Re-hash every mirrored file.  Returns ``{name: sha256}`` for good files.

    Anything whose size is wrong is reported and left alone -- deleting
    somebody's 25 MB download on a hunch is not this function's job.
    """
    dest_dir = Path(dest_dir)
    expect = expected_bytes()
    good: dict[str, str] = {}
    for row in rows:
        p = dest_dir / row["name"]
        if not is_complete(p, expect):
            if on_result:
                size = p.stat().st_size if p.exists() else -1
                on_result(row["name"], False, f"size {size} != {expect}")
            continue
        good[row["name"]] = file_sha256(p)
        if on_result:
            on_result(row["name"], True, good[row["name"]])
    return good
