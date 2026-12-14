"""Shared-machine resource caps.

THIS IS A HARD CONSTRAINT, NOT A GUIDELINE.  This machine is shared.  Nothing
this project runs may take more than 2/3 of any resource -- CPU, RAM or GPU.

Nothing in this repository calls :func:`os.cpu_count` or
:func:`multiprocessing.cpu_count` directly.  Use :func:`worker_count`.  The
reason is not pedantry: an unconstrained BLAS will happily run 64 threads
*inside each of* 40 worker processes, so the pool size alone does not bound
anything.  Call :func:`apply_thread_limits` before any numpy-heavy work.
"""

from __future__ import annotations

import contextlib
import os

__all__ = [
    "worker_count", "thread_env", "apply_thread_limits",
    "memory_cap_gb", "available_memory_gb", "memory_guard",
    "use_gpu", "budget_line",
]

_THREAD_VARS = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
)


def _cfg():
    from .config import load_config
    return load_config().resources


def _affinity() -> int:
    """CPUs this process is actually allowed to run on."""
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:                      # pragma: no cover - non-Linux
        return os.cpu_count() or 1


def worker_count(requested: int | None = None) -> int:
    """Number of worker processes to use, capped by config and by affinity.

    Never returns more than ``resources.max_workers`` from the config, and
    never more than the CPUs this process may actually use.
    """
    cap = min(_cfg().max_workers, _affinity())
    if requested is not None:
        cap = min(cap, int(requested))
    return max(1, cap)


def thread_env(threads: int = 1) -> dict[str, str]:
    """Environment variables that bound per-process BLAS/OpenMP threading.

    Defaults to 1 thread, which is right when running a process pool: total
    load is then ``worker_count()`` and not ``worker_count() * 64``.
    """
    return {v: str(int(threads)) for v in _THREAD_VARS}


def apply_thread_limits(threads: int = 1) -> None:
    """Set the thread-limit variables in this process.

    Call before importing/using numpy-heavy code.  Already-imported BLAS
    libraries may ignore a late change, so call this early.
    """
    os.environ.update(thread_env(threads))


def memory_cap_gb() -> float:
    """Configured memory ceiling for this project, GB."""
    return float(_cfg().max_memory_gb)


def available_memory_gb() -> float:
    """Currently available system memory, GB, from ``/proc/meminfo``."""
    with open("/proc/meminfo") as fh:
        for line in fh:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / 1024 / 1024
    raise RuntimeError("MemAvailable not found in /proc/meminfo")


@contextlib.contextmanager
def memory_guard(need_gb: float):
    """Refuse to start work that would breach the cap or the machine.

    Raises :class:`MemoryError` rather than letting the OOM killer take out
    somebody else's job.
    """
    cap = memory_cap_gb()
    if need_gb > cap:
        raise MemoryError(
            f"request of {need_gb:.1f} GB exceeds this project's "
            f"configured cap of {cap:.1f} GB (shared machine)"
        )
    avail = available_memory_gb()
    if need_gb > avail:
        raise MemoryError(
            f"request of {need_gb:.1f} GB exceeds the {avail:.1f} GB "
            f"currently available on this shared machine"
        )
    yield


def use_gpu() -> bool:
    """Whether this project may use a GPU.  It is ``False`` and should stay so.

    Nothing in W0-W11 as scoped needs one: detection is threshold plus
    morphology, tracking is overlap plus a linear-assignment solve.  If the W4
    CNN upgrades are ever pursued, that is a separate decision that starts by
    checking who else is on the GPUs.
    """
    return bool(_cfg().use_gpu)


def budget_line() -> str:
    """One-line budget banner for a pipeline runner to print on start."""
    return (
        f"resources: workers={worker_count()}/{_affinity()} "
        f"mem_cap={memory_cap_gb():.0f}GB (avail {available_memory_gb():.0f}GB) "
        f"gpu={'on' if use_gpu() else 'off'}"
    )
