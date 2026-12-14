#!/usr/bin/env python
"""W2 stage 1: mirror the SPICE kernel set, and prove it covers the window.

~67 MB from the SolarSoft STEREO mirror, pinned by name and exact size in
``config/project.yaml``.  Once here, nothing in the W2 build path ever touches
the network again -- which is what lets the chain run unattended and be
reproduced years later from the mirror alone.

RUNS UNATTENDED, like every stage in this project.  ``--detach`` puts the job
in its own session; ``--status`` reports from any later shell; and because a
kernel counts as done only when it exists at exactly its expected size,
re-running after any interruption simply finishes the job.

    python pipelines/fetch_kernels.py              # fetch what is missing
    python pipelines/fetch_kernels.py --detach     # start it and walk away
    python pipelines/fetch_kernels.py --status
    python pipelines/fetch_kernels.py --verify     # re-hash; assert coverage
"""

from __future__ import annotations

import argparse
import datetime as dt
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from stereo_butterflai.config import load_config, config_hash              # noqa: E402
from stereo_butterflai.geometry import kernels                             # noqa: E402
from stereo_butterflai.harvest import runner                               # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest    # noqa: E402

STAGE = "kernels"
PREFIX = "w2"


def _window(cfg) -> tuple[dt.datetime, dt.datetime]:
    h = cfg.era["harvest"]
    to_dt = lambda d: dt.datetime(d.year, d.month, d.day)      # noqa: E731
    return to_dt(h.start), to_dt(h.end)


def report_coverage(cfg) -> int:
    """Print the SPK coverage of every observer against the harvest window.

    A gap here would otherwise surface as a SPICE error thousands of frames
    into an unattended run -- or not at all, as a column of NaN nobody looked
    at.  STEREO-B legitimately stops: contact was lost 2014-10-01, inside the
    harvest window and after the science window ends, so a short span for B is
    a fact about the mission and is reported as such rather than failed.
    """
    start, end = _window(cfg)
    lost = cfg.geometry["b_contact_lost"]
    bad = 0
    with kernels.furnsh() as sp:
        for name, naif in cfg.geometry["naif_ids"].items():
            ok, msg = kernels.check_coverage(sp, int(naif), start, end)
            spans = kernels.coverage(sp, int(naif))
            lo = sp.et2utc(spans[0][0], "ISOC", 0) if spans else "-"
            hi = sp.et2utc(spans[-1][1], "ISOC", 0) if spans else "-"
            tail = ""
            if not ok and name == "STEREO-B":
                tail = f"  (expected: contact lost {lost})"
                ok = True
            print(f"  {'PASS' if ok else 'FAIL'}  {name:9s} {lo} .. {hi}   {msg}{tail}")
            bad += 0 if ok else 1
    return bad


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--wait", action="store_true")
    ap.add_argument("--verify", action="store_true",
                    help="re-hash every kernel and report the coverage windows")
    a = ap.parse_args()

    cfg = load_config()

    if a.status:
        return runner.print_status(STAGE)
    if a.wait:
        return runner.wait_for(STAGE)
    if a.detach and not runner.is_detached_child():
        runner.detach(STAGE, prefix=PREFIX,
                      status_cmd="python pipelines/fetch_kernels.py --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    if a.verify:
        print(f"verifying {len(kernels.kernel_rows())} kernels in {kernels.kernel_dir()}")
        bad = []
        good = kernels.verify(on_result=lambda n, ok, m: (
            print(f"  {'ok  ' if ok else 'BAD '} {n:45s} {m[:16]}"),
            None if ok else bad.append(n))[0])
        print(f"{len(good)} good, {len(bad)} bad")
        print("\nSPK coverage against the harvest window:")
        bad_cov = report_coverage(cfg)
        return 1 if (bad or bad_cov) else 0

    todo = kernels.missing()
    print(f"{len(kernels.kernel_rows())} kernels pinned, {len(todo)} to fetch "
          f"-> {kernels.kernel_dir()}")
    if not todo:
        print("mirror already complete")
    else:
        with runner.Runner(STAGE, total=len(todo), prefix=PREFIX) as run:
            def on(res):
                run.log(f"  {'ok  ' if res.ok else 'FAIL'} {res.name} "
                        f"{res.bytes / 1e6:.1f} MB {res.error}")
                run.progress(done=int(res.ok), failed=int(not res.ok), nbytes=res.bytes)
            results = kernels.fetch(todo, on_result=on, should_stop=lambda: run.stopping)
            if any(not r.ok for r in results):
                print("some kernels failed; re-run to resume", flush=True)
                return 1

    print("\nSPK coverage against the harvest window:")
    if report_coverage(cfg):
        return 1

    rows = kernels.kernel_rows()
    man = build_manifest(
        step="W2",
        inputs=[str(r["url"]) for r in rows],
        outputs=[str(r["path"]) for r in rows],
        params={
            "kernel_root": cfg.geometry["kernel_root"],
            "kernels": [{"name": r["name"], "bytes": r["bytes"]} for r in rows],
            "sha256": kernels.verify(),
            "config_hash": config_hash(cfg.raw),
            "note": ("SPICE supplies the position vector; sunpy supplies the "
                     "Carrington convention.  See geometry/ephemeris.py."),
        })
    out = write_manifest(kernels.kernel_dir() / "kernels.manifest.json", man)
    print(f"manifest -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
