#!/usr/bin/env python
"""W2 stage 3: a handful of PNGs, for the burned-in marker cross-check.

NOT A MIRROR.  The PNG product is 8-bit and byte-scaled and this project
builds on the FITS; what the PNGs uniquely carry is the data provider's OWN
observing geometry, burned into the image as annotation.  A dozen frames is
enough to cross-check an ephemeris and to settle which component is the
sub-Earth symbol (OUTLINE section 8), and the decoder written for it is what
W8 reuses for the NOAA labels.

PNG names are ``m360_YYYYMMDD_HHMMSS_304.png`` on a 6-hour cadence, and their
seconds do NOT match the FITS frames' -- so the frames are matched by nearest
timestamp, never by constructing a name.

RUNS UNATTENDED, like every stage.  Size comes from the server's
Content-Length and is then enforced exactly, so a file counts as done only at
full size and a re-run finishes the job.

    python pipelines/fetch_png_sample.py            # fetch + decode
    python pipelines/fetch_png_sample.py --n 12
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from stereo_butterflai.config import load_config                           # noqa: E402
from stereo_butterflai.geometry import png_markers                         # noqa: E402
from stereo_butterflai.harvest import runner                               # noqa: E402
from stereo_butterflai.harvest.mirror import fetch_one                     # noqa: E402
from stereo_butterflai.io import tables                                    # noqa: E402

STAGE = "pngs"
PREFIX = "w2"
NAME_RE = re.compile(r"m360_(\d{8})_(\d{6})_(\d{3})\.png")


def png_dir() -> Path:
    return load_config().path("data_root") / "raw" / "png_markers"


def listing(url: str, session) -> pd.DataFrame:
    html = session.get(url, timeout=120).text
    rows = []
    for m in NAME_RE.finditer(html):
        d, t, w = m.groups()
        rows.append({"name": m.group(0),
                     "t_obs": pd.Timestamp(f"{d}T{t}", tz="UTC"),
                     "wavelength": int(w)})
    return pd.DataFrame(rows).drop_duplicates("name").sort_values("t_obs")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--detach", action="store_true")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--n", type=int, default=12, help="frames to sample")
    a = ap.parse_args()

    if a.status:
        return runner.print_status(STAGE)
    if a.detach and not runner.is_detached_child():
        runner.detach(STAGE, prefix=PREFIX,
                      status_cmd="python pipelines/fetch_png_sample.py --status")
        return 0
    if runner.is_detached_child():
        runner.apply_nice()

    import requests

    cfg = load_config()
    out_dir = png_dir()
    out_dir.mkdir(parents=True, exist_ok=True)
    url = cfg.archive["png_root"].rstrip("/") + "/304/"
    sess = requests.Session()
    sess.headers["User-Agent"] = cfg.harvest["user_agent"]

    print(f"listing {url}", flush=True)
    idx = listing(url, sess)
    sci = cfg.era["science"]
    lo = pd.Timestamp(sci.start, tz="UTC")
    hi = pd.Timestamp(sci.end, tz="UTC")
    inwin = idx[(idx.t_obs >= lo) & (idx.t_obs <= hi)].reset_index(drop=True)
    print(f"{len(idx)} PNGs listed, {len(inwin)} inside the science window", flush=True)

    # Spread the sample evenly across the window: the point of more than one
    # frame is to see whether any residual moves with time (the annual
    # Carrington-convention question), which a clustered sample cannot show.
    picks = inwin.iloc[np.linspace(0, len(inwin) - 1, a.n).round().astype(int)]
    # Always include the frame W0 pinned a marker reading on (defect D9).
    target = pd.Timestamp("2012-03-01T00:06:15", tz="UTC")
    nearest = inwin.iloc[(inwin.t_obs - target).abs().argsort().iloc[0]]
    picks = pd.concat([picks, nearest.to_frame().T]).drop_duplicates("name")

    rows = []
    with runner.Runner(STAGE, total=len(picks), prefix=PREFIX) as run:
        for _, r in picks.iterrows():
            if run.stopping:
                break
            dest = out_dir / r["name"]
            head = sess.head(url + r["name"], timeout=60)
            expect = int(head.headers["Content-Length"])
            res = fetch_one(url + r["name"], dest, session=sess, expect=expect)
            run.progress(done=int(res.ok), failed=int(not res.ok), nbytes=res.bytes)
            if not res.ok:
                run.log(f"  FAIL {r['name']}: {res.error}")
                continue
            dec = png_markers.decode_frame(dest)
            fam = dec["families"]
            run.log(f"  ok   {r['name']}  {dec['n_annotation_px']} annotation px, "
                    f"{len(fam['plus'])} plus, {len(fam['dot'])} dot, "
                    f"{len(fam['ring_candidates'])} ring candidates")
            for family, items in fam.items():
                for c in items:
                    rows.append({"name": r["name"], "t_obs": r["t_obs"],
                                 "family": family, **c})

    df = pd.DataFrame(rows)
    out = out_dir / "markers.parquet"
    tables.write_table(df, out, required=["name", "t_obs", "family", "lon", "lat"])
    print(f"{len(df)} annotation components -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
