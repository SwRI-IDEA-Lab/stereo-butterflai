"""Long jobs that outlive the session that started them.

W1 mirrors 76 GB over a public host.  That is roughly two hours, and the whole
W1 chain is longer than one sitting, so nothing here may depend on an editor
window, an SSH connection or a conversation staying alive.

THE GUARANTEE IS NOT THE DETACHMENT, IT IS THE RESTARTABILITY.  Detaching means
a disconnect costs nothing.  Being idempotent and resuming from durable on-disk
state means even a hard kill costs nothing but the file in flight.  The second
property is the one that matters, and it is the one the tests exercise.

Mechanism, and why this one:

* :func:`detach` re-execs the pipeline with ``start_new_session=True``, so the
  child leads its own session and process group.  When the parent exits the
  child is reparented to init (PPID 1) and no longer belongs to the login
  session's scope.  Checked on this machine: ``KillUserProcesses`` is left at
  the distro default of ``no``, and ``loginctl`` lists sessions in the
  ``closing`` state with live processes, so detached work does survive logout.
* ``systemd --user`` units are NOT used: ``Linger=no`` here, so they would be
  killed on logout -- the opposite of what is wanted.
* ``tmux`` is offered as an alternative for anyone who wants to attach and
  watch, not as the mechanism of record.

State is written atomically (temp + :func:`os.replace`), so a reader polling
``--status`` from another session never sees half a file.
"""

from __future__ import annotations

import datetime as dt
import fcntl
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

from ..config import load_config, repo_root

__all__ = ["Runner", "detach", "read_state", "pid_alive", "print_status", "wait_for"]

_DETACH_ENV = "STEREO_BFLY_DETACHED"


def _utc() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


def pid_alive(pid: int | None) -> bool:
    if not pid:
        return False
    try:
        os.kill(int(pid), 0)
    except (OSError, ValueError):
        return False
    return True


def read_state(path: str | Path) -> dict[str, Any]:
    """Read a state file.  Returns ``{}`` if it is absent or mid-write."""
    try:
        return json.loads(Path(path).read_text())
    except (FileNotFoundError, json.JSONDecodeError):
        return {}


class Runner:
    """Lock, log, state file and signal handling for one pipeline stage.

    Use as a context manager.  Entering acquires the lock (refusing rather than
    racing an existing run) and writes the opening state; leaving records the
    outcome.  Inside the loop, call :meth:`progress` as work completes and
    check :attr:`stopping` between items.
    """

    def __init__(self, stage: str, *, total: int = 0, state_path: str | Path | None = None,
                 prefix: str = "w1"):
        cfg = load_config()
        self.stage = stage
        self.prefix = prefix
        self.total = total
        self.cfg = cfg
        self.root = repo_root()
        self.lock_path = cfg.path("data_root") / "raw" / f".{prefix}_{stage}.lock"
        self.pid_path = cfg.path("data_root") / "raw" / f".{prefix}_{stage}.pid"
        self.state_path = Path(state_path) if state_path else (
            cfg.path("data_root") / "raw" / f"{stage}_state.json")
        self.log_dir = cfg.path("logs")
        self.stopping = False
        self._fd: int | None = None
        self._counts = {"done": 0, "failed": 0, "skipped": 0}
        self._bytes = 0
        self._t0 = time.time()
        self._last_flush = 0.0
        self._extra: dict[str, Any] = {}

    # ----------------------------------------------------------- lifecycle

    def __enter__(self) -> "Runner":
        for p in (self.lock_path.parent, self.state_path.parent, self.log_dir):
            p.mkdir(parents=True, exist_ok=True)
        self._fd = os.open(self.lock_path, os.O_CREAT | os.O_RDWR, 0o644)
        try:
            fcntl.flock(self._fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            os.close(self._fd)
            self._fd = None
            prev = read_state(self.state_path)
            raise RuntimeError(
                f"another {self.stage} run already holds {self.lock_path} "
                f"(pid {prev.get('pid')}); use --status to see where it is"
            ) from None
        self.pid_path.write_text(f"{os.getpid()}\n")
        for sig in (signal.SIGTERM, signal.SIGINT):
            signal.signal(sig, self._on_signal)
        self._t0 = time.time()
        self.flush(status="running")
        self.log(f"{self.stage}: started, pid {os.getpid()}, {self.total} items")
        return self

    def __exit__(self, exc_type, exc, tb) -> bool:
        status = ("interrupted" if self.stopping else
                  "failed" if exc_type else
                  "complete" if self._counts["failed"] == 0 else "complete_with_errors")
        self.flush(status=status, force=True)
        self.log(f"{self.stage}: {status} -- {self.summary()}")
        if self._fd is not None:
            fcntl.flock(self._fd, fcntl.LOCK_UN)
            os.close(self._fd)
        self.pid_path.unlink(missing_ok=True)
        return False

    def _on_signal(self, signum, frame) -> None:
        # Do not die here.  Set the flag, let the loop finish the item it is on
        # and flush: a half-written .part is a valid resume point, a half-written
        # state file is not.
        self.stopping = True
        self.log(f"{self.stage}: signal {signum} received; finishing current item")

    # --------------------------------------------------------------- output

    def log(self, msg: str) -> None:
        line = f"{_utc()}  {msg}"
        print(line, flush=True)

    def progress(self, *, done: int = 0, failed: int = 0, skipped: int = 0,
                 nbytes: int = 0, **extra: Any) -> None:
        self._counts["done"] += done
        self._counts["failed"] += failed
        self._counts["skipped"] += skipped
        self._bytes += nbytes
        self._extra.update(extra)
        self.flush()

    def flush(self, *, status: str = "running", force: bool = False,
              every: float = 10.0) -> None:
        now = time.time()
        if not force and now - self._last_flush < every:
            return
        self._last_flush = now
        elapsed = now - self._t0
        handled = self._counts["done"] + self._counts["failed"] + self._counts["skipped"]
        rate = handled / elapsed if elapsed > 0 else 0.0
        remaining = max(self.total - handled, 0)
        state = {
            "stage": self.stage,
            "status": status,
            "pid": os.getpid(),
            "started_utc": dt.datetime.fromtimestamp(self._t0, dt.timezone.utc)
                             .isoformat(timespec="seconds"),
            "updated_utc": _utc(),
            "total": self.total,
            **self._counts,
            "remaining": remaining,
            "bytes": self._bytes,
            "elapsed_s": round(elapsed, 1),
            "items_per_s": round(rate, 3),
            "eta_s": round(remaining / rate, 0) if rate > 0 and remaining else 0,
            **self._extra,
        }
        tmp = self.state_path.with_suffix(self.state_path.suffix + ".tmp")
        tmp.write_text(json.dumps(state, indent=2, sort_keys=True) + "\n")
        os.replace(tmp, self.state_path)   # atomic: a reader never sees half

    def summary(self) -> str:
        c = self._counts
        gb = self._bytes / 1e9
        return (f"{c['done']} done, {c['skipped']} skipped, {c['failed']} failed, "
                f"{gb:.1f} GB, {time.time() - self._t0:.0f}s")


# ------------------------------------------------------------------ detaching

def detach(stage: str, argv: list[str] | None = None, *, prefix: str = "w1",
           status_cmd: str | None = None) -> int:
    """Re-exec this program detached from the current session.  Returns the PID.

    The child gets its own session (``start_new_session=True``), stdout and
    stderr appended to a timestamped log with a stable ``*_latest.log`` symlink
    beside it, stdin on /dev/null, and ``STEREO_BFLY_DETACHED=1`` so it does not
    detach again.  The parent returns immediately; when it exits, the child is
    reparented to init.
    """
    cfg = load_config()
    log_dir = cfg.path("logs")
    log_dir.mkdir(parents=True, exist_ok=True)
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    log_path = log_dir / f"{prefix}_{stage}_{stamp}.log"
    latest = log_dir / f"{prefix}_{stage}_latest.log"

    args = [a for a in (argv if argv is not None else sys.argv[1:]) if a != "--detach"]
    cmd = [sys.executable, "-u", str(Path(sys.argv[0]).resolve()), *args]

    env = dict(os.environ)
    env[_DETACH_ENV] = "1"
    env["PYTHONUNBUFFERED"] = "1"

    with open(log_path, "ab") as lf, open(os.devnull, "rb") as devnull:
        proc = subprocess.Popen(
            cmd, cwd=repo_root(), env=env,
            stdin=devnull, stdout=lf, stderr=subprocess.STDOUT,
            start_new_session=True,
        )
    latest.unlink(missing_ok=True)
    latest.symlink_to(log_path.name)
    print(f"{stage} detached: pid {proc.pid}")
    print(f"  log    {log_path}")
    print(f"  follow tail -f {latest}")
    print(f"  check  {status_cmd or f'python pipelines/{stage}.py --status'}")
    return proc.pid


def is_detached_child() -> bool:
    return os.environ.get(_DETACH_ENV) == "1"


def apply_nice() -> None:
    """Lower this process's priority.  Shared machine; a 2 h job yields."""
    try:
        os.nice(int(load_config().resources.nice))
    except OSError:                                  # pragma: no cover
        pass


# -------------------------------------------------------------------- status

def print_status(stage: str, state_path: str | Path | None = None) -> int:
    cfg = load_config()
    state_path = Path(state_path) if state_path else (
        cfg.path("data_root") / "raw" / f"{stage}_state.json")
    st = read_state(state_path)
    if not st:
        print(f"{stage}: no state file at {state_path} -- never started here")
        return 1
    alive = pid_alive(st.get("pid"))
    print(f"{stage}: {st.get('status')}  (pid {st.get('pid')} "
          f"{'alive' if alive else 'not running'})")
    print(f"  started {st.get('started_utc')}   updated {st.get('updated_utc')}")
    print(f"  {st.get('done', 0)} done / {st.get('skipped', 0)} skipped / "
          f"{st.get('failed', 0)} failed / {st.get('remaining', 0)} remaining "
          f"of {st.get('total', 0)}")
    if st.get("bytes"):
        print(f"  {st['bytes'] / 1e9:.1f} GB at {st.get('items_per_s', 0)} items/s")
    if st.get("eta_s"):
        print(f"  ETA {st['eta_s'] / 60:.0f} min")
    if st.get("status") == "running" and not alive:
        print("  WARNING: state says running but the pid is gone -- the job was "
              "killed. Re-run the same command; it resumes.")
        return 2
    return 0 if st.get("status", "").startswith("complete") else 1


def wait_for(stage: str, state_path: str | Path | None = None,
             poll: float = 15.0) -> int:
    """Block until the stage stops running.  For when a session IS available."""
    cfg = load_config()
    state_path = Path(state_path) if state_path else (
        cfg.path("data_root") / "raw" / f"{stage}_state.json")
    while True:
        st = read_state(state_path)
        if st and (st.get("status") != "running" or not pid_alive(st.get("pid"))):
            return print_status(stage, state_path)
        time.sleep(poll)
