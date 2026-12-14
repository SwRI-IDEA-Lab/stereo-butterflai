#!/usr/bin/env python
"""W1 stage 1: mirror the JHU/APL 304 A FITS archive.

Snapshots the archive listing, then downloads every frame in the configured
harvest window into ``paths.raw_fits``, resuming and verifying as it goes.

RUNS UNATTENDED.  ``--detach`` puts the job in its own session with its output
in a log, so closing the editor, dropping the SSH connection or ending the
conversation that started it changes nothing.  ``--status`` reports from any
later shell.  And because a file counts as done only when it exists at exactly
the expected size, re-running after any interruption simply finishes the job.

    python pipelines/harvest_fits.py --dry-run     # what it would do
    python pipelines/harvest_fits.py --detach      # start it and walk away
    python pipelines/harvest_fits.py --status      # where did it get to
    python pipelines/harvest_fits.py --verify      # re-hash the mirror
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from stereo_butterflai import resources                               # noqa: E402
from stereo_butterflai.config import load_config                      # noqa: E402
from stereo_butterflai.harvest import index, mirror, runner           # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest  # noqa: E402

STAGE = "harvest"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--detach", action="store_true",
                    help="run in a new session, logged, and return immediately")
    ap.add_argument("--status", action="store_true", help="report and exit")
    ap.add_argument("--wait", action="store_true", help="block until the run ends")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--verify", action="store_true",
                    help="re-hash every mirrored file and report mismatches")
    ap.add_argument("--limit", type=int, default=0, help="first N files only (smoke test)")
    ap.add_argument("--refresh-index", action="store_true",
                    help="refetch the archive listing even if a snapshot exists")
    a = ap.parse_args()

    cfg = load_config()
    raw_dir = cfg.path("raw_fits")
    snap_dir = cfg.path("data_root") / "raw"

    if a.status:
        return runner.print_status(STAGE)
    if a.wait:
        return runner.wait_for(STAGE)
    if a.detach and not runner.is_detached_child():
        runner.detach(STAGE, status_cmd="python pipelines/harvest_fits.py --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    # ---------------------------------------------------------------- index
    snap = snap_dir / "archive_index_304fits.parquet"
    if a.refresh_index or not snap.exists():
        print(f"fetching archive listing: {cfg.archive['fits_root']}", flush=True)
        html = index.fetch_index()
        df = index.parse_index(html)
        paths = index.snapshot_index(snap_dir, html, df)
        write_manifest(
            snap_dir / "archive_index_304fits.manifest.json",
            build_manifest(step="W1", outputs=list(paths.values()),
                           params={"source": cfg.archive["fits_root"],
                                   "n_files": int(len(df))}),
        )
        print(f"  {len(df)} files listed, snapshot -> {paths['parquet']}", flush=True)
    else:
        df = index.load_index(snap_dir)
        print(f"using existing index snapshot: {len(df)} files", flush=True)

    hv = cfg.era["harvest"]
    rows = index.select_window(df, hv.start, hv.end)
    if a.limit:
        rows = rows.head(a.limit)
    work = rows.to_dict("records")
    expect = mirror.expected_bytes()
    pending = [r for r in work if not mirror.is_complete(raw_dir / r["name"], expect)]

    print(f"harvest window {hv.start} .. {hv.end}: {len(work)} frames, "
          f"{len(pending)} still to fetch "
          f"({len(pending) * expect / 1e9:.1f} GB)", flush=True)
    print(resources.budget_line(), flush=True)

    if a.dry_run:
        secs = len(pending) * 8.7 / max(int(cfg.harvest["connections"]), 1)
        print(f"dry run: would fetch {len(pending)} files with "
              f"{cfg.harvest['connections']} connections, ~{secs / 3600:.1f} h")
        return 0

    # --------------------------------------------------------------- verify
    if a.verify:
        bad = []
        good = mirror.verify(
            work, raw_dir,
            on_result=lambda n, ok, msg: None if ok else bad.append((n, msg)))
        print(f"verified {len(good)} files, {len(bad)} bad")
        for n, msg in bad[:20]:
            print(f"  BAD {n}: {msg}")
        import json
        (snap_dir / "mirror_sha256.json").write_text(
            json.dumps(good, indent=0, sort_keys=True) + "\n")
        print(f"sha256 for {len(good)} files -> {snap_dir / 'mirror_sha256.json'}")
        return 0 if not bad else 1

    # --------------------------------------------------------------- mirror
    with runner.Runner(STAGE, total=len(work)) as run:
        run.progress(skipped=len(work) - len(pending))

        def report(res: mirror.FetchResult) -> None:
            if res.ok:
                run.progress(done=0 if res.skipped else 1,
                             skipped=1 if res.skipped else 0,
                             nbytes=res.bytes)
            else:
                run.progress(failed=1)
                run.log(f"FAILED {res.name} after {res.attempts} attempts: {res.error}")

        results = mirror.mirror(pending, raw_dir,
                                on_result=report,
                                should_stop=lambda: run.stopping)
        failed = [r for r in results if not r.ok]
        run.flush(force=True)

    print(f"mirror: {len(results) - len(failed)} fetched, {len(failed)} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
