#!/usr/bin/env python
"""Mirror the 6-hourly synchronic PNG series, in two phases.  (Arm D's input.)

**Outside the hashed stage chain**, like the rest of the splitting probe: it
writes under ``data/raw/png_series/`` and declares nothing stale.  It is
nonetheless a real harvest and obeys every W1 rule -- detachable, resumable,
locked, polite, and verified against something other than its own download.

WHAT IT FETCHES, AND WHY THAT IS THE HONEST CONSTRUCTION.  The science window
is 1294 days at a 6-hour cadence = 5176 epochs, so a +/- 7 day event window is
57 epochs and a hundred of them cover 1400 days of a 1294-day series.  Any
large event set saturates the window, and mirroring it once is both cheaper
and reusable: OUTLINE section 2 and W8 want these same PNGs for the burned-in
NOAA active-region numbers, which is a free near-side validation set.

THREE CHANNELS, NOT FOUR.  ``EUV_synchronic/euvi_aia/`` serves 195, 284 and
304.  ``euvi_aia/171/`` is a 404 and the product index lists no 171 anywhere,
so the temperature sequence is 0.08, 1.4 and 1.8 MK with no 1.0 MK rung.  An
earlier reading of the product page said otherwise and it was wrong; the
decision to include 171 rested on it.

TWO PHASES, ONE LEDGER.  Phase 1 is the 40 stratified events at +/- 5 days,
so Arm D can start while the bulk loads.  Phase 2 is the complement.  Both
append to the same ``runstate`` ledger keyed on the file's own name, so phase
2 never refetches a phase 1 file and either phase resumes where it stopped.

THE EVENTS ARE STRATIFIED, NOT SELECTED.  Phase 1's events are drawn evenly
across the 304 saddle-depth range measured by ``probe_splitting_signals.py``
-- evenly across the range, NOT from one end of it.  Picking the deepest
saddles would make Arm D a test of the cases Arm A already answers.

PNG HAS NO FREE INTEGRITY CHECK.  ``harvest.mirror`` gets one from
``expected_bytes = 25945920`` exactly, true of every FITS in the archive.
PNGs vary in size, so "complete" here means **it decodes as an RGB PNG whose
panel is found where the panel belongs**, with its sha256 recorded.
``verify_pngs.py`` re-runs that over the mirror and must report 0 bad.

    python pipelines/harvest_pngs.py --phase 1 --detach
    python pipelines/harvest_pngs.py --status
    python pipelines/harvest_pngs.py --phase 2 --detach
    python pipelines/harvest_pngs.py --verify
"""

from __future__ import annotations

import argparse
import re
import sys
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "pipelines"))

from stereo_butterflai import resources, runstate                      # noqa: E402
from stereo_butterflai.config import load_config                       # noqa: E402
from stereo_butterflai.harvest import runner                           # noqa: E402
from stereo_butterflai.harvest.mirror import fetch_one                 # noqa: E402
from stereo_butterflai.geometry import png_markers                     # noqa: E402
from stereo_butterflai.io import png_map                               # noqa: E402
from stereo_butterflai.provenance import file_sha256                   # noqa: E402

from _w6b_common import (PNG_FAMILY, kinematic_path, pairs_path,       # noqa: E402
                         png_channels, png_dir, probe_dir)

STAGE = "png_series"
PREFIX = "w6b"
NAME_RE = re.compile(r"m360_(\d{8})_(\d{6})_(\d{3})\.png")

#: Phase 1: how many events, and how wide a window round each.  The PI's
#: choice: enough to run Arm D at once, small enough to finish in minutes.
N_EVENTS = 40
EVENT_PAD_DAYS = 5.0


def ledger_path() -> Path:
    return png_dir() / "png_mirror_ledger.jsonl"


def index_path() -> Path:
    return png_dir() / "png_index.parquet"


def _listing(session, root: str, wave: int) -> pd.DataFrame:
    url = f"{root}/{PNG_FAMILY}/{wave}/"
    html = session.get(url, timeout=300).text
    rows = []
    for m in NAME_RE.finditer(html):
        d, t, w = m.groups()
        rows.append({"name": m.group(0), "url": url + m.group(0),
                     "t_obs": pd.Timestamp(f"{d}T{t}", tz="UTC"),
                     "wavelength": int(w)})
    if not rows:
        raise RuntimeError(f"{url} listed no PNGs -- the archive moved, or "
                           f"channel {wave} is not served (171 is not)")
    return pd.DataFrame(rows).drop_duplicates("name").sort_values("t_obs")


def build_index(session=None) -> pd.DataFrame:
    """The full listing of every served channel inside the science window."""
    cfg = load_config()
    if session is None:
        import requests
        session = requests.Session()
        session.headers["User-Agent"] = cfg.harvest["user_agent"]
    root = cfg.archive["png_root"].rstrip("/").rsplit("/", 1)[0]
    sci = cfg.era["science"]
    lo = pd.Timestamp(sci.start, tz="UTC")
    hi = pd.Timestamp(sci.end, tz="UTC") + pd.Timedelta(days=1)
    out = []
    for w in png_channels:
        d = _listing(session, root, w)
        inwin = d[(d.t_obs >= lo) & (d.t_obs <= hi)]
        print(f"  {w:>3} A: {len(d):5d} listed, {len(inwin):5d} in window",
              flush=True)
        out.append(inwin)
    df = pd.concat(out, ignore_index=True).sort_values(["t_obs",
                                                        "wavelength"])
    return df.reset_index(drop=True)


def event_epochs() -> pd.DataFrame:
    """Phase 1's windows: 40 pair-runs spread evenly across saddle depth.

    Drawn from the probe's own Arm A output, stratified on
    ``depth_aperture_pct`` -- the only Arm A statistic that transfers to a
    byte-scaled product at all, so it is the axis Arm D will be read along.
    Evenly across its range, which is what makes this a coverage sample and
    not a selection on the answer.
    """
    sp = pd.read_parquet(pairs_path())
    kin = pd.read_parquet(kinematic_path())
    pe = sp.groupby(["set_tag", "uid_a", "uid_b"]).agg(
        depth=("depth_aperture_pct", "median"),
        pos=("pos", "median")).reset_index()
    runs = kin[["set_tag", "uid_a", "uid_b", "run_key", "n_epochs"]]
    d = pe.merge(runs, on=["set_tag", "uid_a", "uid_b"], how="inner")
    d = d[np.isfinite(d.depth) & (d.n_epochs >= 2)].sort_values("depth")
    if d.empty:
        raise RuntimeError("no Arm A rows: run probe_splitting_signals.py "
                           "before phase 1")
    take = np.linspace(0, len(d) - 1, min(N_EVENTS, len(d)))
    return d.iloc[np.unique(take.round().astype(int))].reset_index(drop=True)


def phase_windows(idx: pd.DataFrame) -> pd.DataFrame:
    """Phase 1's rows of ``idx``: everything inside an event window."""
    from _w3_common import science_frames
    sci = science_frames().reset_index(drop=True)
    ev = event_epochs()
    keep = np.zeros(len(idx), dtype=bool)
    tv = idx.t_obs.values
    for r in ev.itertuples():
        mid = sci.t_obs.iloc[int(min(max(r.pos, 0), len(sci) - 1))]
        lo = (mid - pd.Timedelta(days=EVENT_PAD_DAYS)).to_datetime64()
        hi = (mid + pd.Timedelta(days=EVENT_PAD_DAYS)).to_datetime64()
        keep |= (tv >= lo) & (tv <= hi)
    out = idx[keep].copy()
    out["n_events"] = len(ev)
    return out


def check_png(path: Path, want_decoded: bool = False):
    """Completeness, for a product with no fixed size.

    Not "the file is non-empty" and not "PIL opened it": the panel must be
    FOUND, at the rows and columns the panel occupies, because a truncated
    PNG can still decode to a short image and a short image would silently
    become a short map.

    With `want_decoded`, returns the decoded frame as a third value (None on
    failure) so a caller that is already paying for the decode can measure
    the frame rather than decode it a second time: a full-mirror coverage
    scan and a full-mirror verification are the same 15 536 decodes.
    """
    def out(ok, why, dec=None):
        return (ok, why, dec) if want_decoded else (ok, why)

    try:
        dec = png_map.decode(path)
    except Exception as e:                                # noqa: BLE001
        return out(False, f"{type(e).__name__}: {e}")
    r0, r1, c0, c1 = png_markers.PANEL
    want = (r1 - r0, c1 - c0)
    if dec.index.shape != want:
        return out(False, f"panel {dec.index.shape} != {want}", dec)
    if dec.n_levels < 64:
        return out(False, f"only {dec.n_levels} palette levels", dec)
    return out(True, "", dec)


def _fetch(rows: pd.DataFrame, run: runner.Runner, ledger: Path,
           session_factory) -> None:
    local = threading.local()
    lock = threading.Lock()
    nconn = resources.worker_count(int(load_config().harvest["connections"]))

    def one(r) -> dict:
        if getattr(local, "session", None) is None:
            local.session = session_factory()
        dest = png_dir() / str(r.wavelength) / r.name
        dest.parent.mkdir(parents=True, exist_ok=True)
        if dest.exists():
            ok, _why = check_png(dest)
            if ok:
                # Hash it even though nothing was downloaded.  A ledger row
                # whose sha256 is blank records that a file EXISTED, not
                # what it contained, and verify_pngs would then have nothing
                # independent to re-hash against.
                return {"name": r.name, "status": "skipped",
                        "bytes": dest.stat().st_size,
                        "sha256": file_sha256(dest)}
            dest.unlink()      # present but undecodable: refetch, never keep
        # PNGs vary in size, so the expected length has to be ASKED FOR.
        # fetch_one defaults to the FITS archive's exact 25945920 bytes --
        # a free integrity check there, and here a guaranteed failure on
        # every single file.  One HEAD per file is the price of keeping the
        # same resumable, atomically-replaced fetcher.
        try:
            head = local.session.head(r.url, timeout=60)
            expect = int(head.headers["Content-Length"])
        except Exception as e:                            # noqa: BLE001
            return {"name": r.name, "status": "failed", "bytes": 0,
                    "error": f"HEAD failed: {type(e).__name__}: {e}"}
        res = fetch_one(r.url, dest, session=local.session, expect=expect)
        if not res.ok:
            return {"name": r.name, "status": "failed", "bytes": 0,
                    "error": res.error}
        ok, why = check_png(dest)
        if not ok:
            return {"name": r.name, "status": "failed", "bytes": res.bytes,
                    "error": f"decoded badly: {why}"}
        return {"name": r.name, "status": "done", "bytes": res.bytes,
                "sha256": file_sha256(dest)}

    with ThreadPoolExecutor(max_workers=nconn) as pool:
        futs = {}
        for r in rows.itertuples():
            if run.stopping:
                break
            futs[pool.submit(one, r)] = r
            if len(futs) >= nconn * 4:
                for f in as_completed(list(futs)):
                    res = f.result()
                    futs.pop(f, None)
                    with lock:
                        _record(run, ledger, res)
                    if len(futs) < nconn * 2:
                        break
                if run.stopping:
                    break
        for f in as_completed(list(futs)):
            with lock:
                _record(run, ledger, f.result())


def _record(run: runner.Runner, ledger: Path, res: dict) -> None:
    st = res["status"]
    run.progress(done=int(st == "done"), failed=int(st == "failed"),
                 skipped=int(st == "skipped"), nbytes=res.get("bytes", 0))
    if st == "failed":
        run.log(f"  FAIL {res['name']}: {res.get('error')}")
        return
    # `path` and `ok` are REQUIRED by runstate.read_ledger: it keys on
    # row["path"] and drops anything whose `ok` is falsy, because a failure
    # is a record and not a completion.  The first version wrote `name` and
    # `status` instead, so the ledger was write-only -- 11 826 rows that
    # read_ledger returned none of.  Resume still worked, because `one()`
    # re-decodes whatever is already on disk, and that is exactly why the
    # defect was invisible: the fallback covered for the mechanism the
    # docstring advertised.
    runstate.append_ledger(ledger, {"path": res["name"], "ok": True,
                                    "status": st,
                                    "bytes": int(res.get("bytes", 0)),
                                    "sha256": res.get("sha256", "")})


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--phase", type=int, choices=(1, 2), default=1)
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--refresh-index", action="store_true")
    a = ap.parse_args()

    if a.status:
        return runner.print_status(STAGE)
    png_dir().mkdir(parents=True, exist_ok=True)

    if a.verify:
        return verify_mirror()

    if a.detach and not runner.is_detached_child():
        runner.detach(STAGE, prefix=PREFIX,
                      status_cmd="python pipelines/harvest_pngs.py --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    import requests
    cfg = load_config()

    def factory():
        s = requests.Session()
        s.headers["User-Agent"] = cfg.harvest["user_agent"]
        return s

    if a.refresh_index or not index_path().exists():
        print("listing the PNG archive", flush=True)
        idx = build_index(factory())
        idx.to_parquet(index_path(), index=False)
    else:
        idx = pd.read_parquet(index_path())
    print(f"{len(idx)} PNGs in the science window over "
          f"{len(png_channels)} channels", flush=True)

    p1 = phase_windows(idx)
    rows = p1 if a.phase == 1 else idx[~idx.name.isin(set(p1.name))]
    # The ledger is shared, so phase 2 never refetches phase 1's files.
    # read_ledger returns a DICT keyed on path, not a list of rows.
    led = runstate.read_ledger(ledger_path())
    done = {k for k, r in led.items()
            if r.get("status") in ("done", "skipped")}
    todo = rows[~rows.name.isin(done)].reset_index(drop=True)
    gb = len(todo) * 0.57e6 / 1e9
    print(f"phase {a.phase}: {len(rows)} files "
          f"({p1.n_events.iloc[0] if len(p1) else 0} events, "
          f"+/- {EVENT_PAD_DAYS:g} d)"
          if a.phase == 1 else
          f"phase 2: {len(rows)} files (the complement of phase 1)",
          flush=True)
    print(f"  {len(done)} already in the ledger, {len(todo)} to fetch "
          f"(~{gb:.1f} GB)", flush=True)

    with runner.Runner(STAGE, total=len(todo), prefix=PREFIX) as run:
        run.progress(phase=a.phase)
        _fetch(todo, run, ledger_path(), factory)
    return 0


def verify_mirror() -> int:
    """Re-decode every mirrored PNG.  Must report 0 bad."""
    files = sorted(p for w in png_channels
                   for p in (png_dir() / str(w)).glob("m360_*.png"))
    bad = []
    for p in files:
        ok, why = check_png(p)
        if not ok:
            bad.append((p.name, why))
    print(f"{len(files)} PNGs checked, {len(bad)} bad")
    for n, w in bad[:20]:
        print(f"  BAD {n}: {w}")
    rec = pd.DataFrame({"name": [p.name for p in files],
                        "wavelength": [int(p.parent.name) for p in files],
                        "bytes": [p.stat().st_size for p in files],
                        "ok": [p.name not in {b[0] for b in bad}
                               for p in files]})
    rec.to_parquet(probe_dir() / "png_mirror_verify.parquet", index=False)
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
