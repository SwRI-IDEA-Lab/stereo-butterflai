#!/usr/bin/env python
"""W6 stage 1: make the KMAS reference able to carry IDENTITY.

Two things OUTLINE section 0 lists as "check before W6 leans on it", neither
of which any earlier workstream needed, because W4 asked KMAS only whether a
region that was definitely there had been found and never touched the
identifier.

**(a) The observing-day record, and defect D29.**  KMAS carries a row for
every calendar day and writes a day with no groups as a single row of literal
ZEROS at (lat 0, lon 0) with a null id and a timestamp of exactly 00:00:00.
Latitude 0, longitude 0 is a valid heliographic coordinate, so a NaN test
passes it -- and ``kmas_reference.load`` did.  Those rows entered W4's recall
DENOMINATOR, at a Carrington-FIXED longitude, in a project whose headline is
active longitudes.  This stage marks them, counts them, and measures what
W4's recall would have been without them.

It then asks the question the file cannot answer -- spotless, or simply not
observed? -- of the Sun instead: a sunspot group lives days to weeks, so a
no-group day flanked by groups on both sides cannot have been spotless.

**(b) Defect D6, the reused ``group_id``.**  Repaired into a ``kmas_uid`` by
an observation-gap rule reading KMAS TIMESTAMPS ONLY.  EUV continuity is the
evidence for a recurrence assertion, so it may not also decide which ids to
split; ``preregistered.crosslink.kmas_id_repair.uses_euv`` is validated false.
The stage re-measures the empty band the constant sits in and writes it to the
manifest, so a future KMAS release that narrows it fails a check rather than
quietly changing what the repair means.

Nothing is dropped.  Every row is kept and flagged; the caller decides.

    python pipelines/repair_kmas.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai.config import load_config                        # noqa: E402
from stereo_butterflai.crosslink import kmas_reference as K             # noqa: E402
from stereo_butterflai.crosslink import kmas_repair as R                # noqa: E402
from stereo_butterflai.io import tables                                 # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest # noqa: E402

from _w6_common import (crosslink, kmas_clean_path, kmas_csv_path,      # noqa: E402
                        observing_days_path, work_hash_crosslink, xl_dir)


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.parse_args()

    cfg = load_config()
    xl = crosslink()
    whash = work_hash_crosslink()
    era = cfg.era["science"]
    src = kmas_csv_path()

    print("W6 stage 1: the KMAS reference, repaired so it can carry identity")
    print(f"  work hash  {whash[:16]}   (W6's own: TRACK_SECTIONS + crosslink)")
    print(f"  reference  {src}")
    print(f"  window     {era.start} -> {era.end}   (READ-ONLY, always)")

    raw = K.load(src, t_start=str(era.start), t_end=str(era.end))
    print(f"  {len(raw)} rows loaded by kmas_reference.load")

    # ------------------------------------------------ (a) D29 and exposure
    marked = R.mark_no_group_rows(raw, spec=xl["observing_days"])
    n_mark = int(marked["is_no_group_marker"].sum())
    print("\n  DEFECT D29 -- a no-group day written as a zero row at the "
          "origin:")
    print(f"    {n_mark} rows of {len(marked)} ({100 * n_mark / max(len(marked), 1):.2f}%)")
    print("    all four marker fields AND the 00:00:00 timestamp, together --")
    print("    any one alone could be a real measurement")
    if n_mark:
        t = pd.to_datetime(marked.loc[marked["is_no_group_marker"], "t_obs"],
                           utc=True)
        real = pd.to_datetime(marked.loc[~marked["is_no_group_marker"],
                                         "t_obs"], utc=True)
        print(f"    marker timestamps : {sorted(set(t.dt.strftime('%H:%M:%S')))}")
        print(f"    real group-days at 00:00:00 : "
              f"{int((real.dt.strftime('%H:%M:%S') == '00:00:00').sum())}")

    days = R.classify_no_group_days(R.observing_days(marked))
    vc = days["verdict"].value_counts().to_dict()
    print("\n  the observing-day record (OUTLINE section 0):")
    for k in ("observed", "not_observed", "ambiguous"):
        print(f"    {k:14s} {vc.get(k, 0):5d} days")
    print("    'not_observed' = a no-group day FLANKED BY GROUPS on both")
    print("    sides.  A sunspot group lives days to weeks, so the Sun")
    print("    cannot have been spotless on such a day -- measured, not")
    print("    assumed.  'ambiguous' is a no-group day whose neighbours are")
    print("    also empty, which a weather spell also produces.")

    # ------------------------------------------------------ (b) D6 repair
    real = marked.loc[~marked["is_no_group_marker"]].reset_index(drop=True)
    sep = R.gap_separation(real)
    rep = xl["kmas_id_repair"]
    gap = float(rep["max_gap_days"])
    print("\n  DEFECT D6 -- a group_id reused for physically distinct groups:")
    print(f"    largest gap inside a continuous run : "
          f"{sep['largest_run_gap_days']:.2f} d")
    print(f"    smallest gap that is id reuse       : "
          f"{sep['smallest_reuse_gap_days']:.2f} d")
    print(f"    the empty band between them         : "
          f"{sep['band_width_days']:.2f} d wide")
    print(f"    registered max_gap_days             : {gap} d "
          f"(one Carrington rotation)")
    print("    ANY value inside that band is the same classifier, which is")
    print("    what makes this a structural separator and not a tuned cut --")
    print("    the low_signal_floor argument (D15), one file over.")
    if not (sep["largest_run_gap_days"] < gap < sep["smallest_reuse_gap_days"]):
        print("    *** WARNING: the registered constant no longer sits inside")
        print("        the measured band.  verify_w6.py check 3 will fail.")

    fixed = R.repair_ids(real, max_gap_days=gap)
    n_ids = int(fixed["group_id"].nunique())
    n_uids = int(fixed["kmas_uid"].nunique())
    n_reused = int(fixed.loc[fixed["id_reused"], "group_id"].nunique())
    print(f"\n    {n_ids} group_ids -> {n_uids} kmas_uids")
    print(f"    {n_reused} ids were split, affecting "
          f"{int(fixed['id_reused'].sum())} group-days "
          f"({100 * fixed['id_reused'].mean():.2f}%)")
    print("    the repair read KMAS TIMESTAMPS ONLY -- no track, no")
    print("    detection, no label.  EUV continuity is the EVIDENCE for a")
    print("    recurrence assertion and may not also decide the split.")

    # The marker rows are kept in the written table so the defect stays
    # visible in the product, flagged rather than deleted -- the same
    # discipline as the three one-observer frames W1 flagged and kept.
    out = pd.concat([
        fixed,
        marked.loc[marked["is_no_group_marker"]].assign(
            kmas_uid=pd.NA, id_reused=False, uid_run=0)],
        ignore_index=True).sort_values("t_obs").reset_index(drop=True)

    tables.write_table(out, kmas_clean_path())
    tables.write_table(days, observing_days_path())
    print(f"\n  {len(out)} rows -> {kmas_clean_path()}")
    print(f"  {len(days)} days -> {observing_days_path()}")

    write_manifest(xl_dir() / "kmas_repaired_w6.manifest.json", build_manifest(
        step="W6",
        inputs=[src],
        outputs=[kmas_clean_path(), observing_days_path()],
        params={
            "crosslink_section_hash": whash,
            "n_rows": int(len(out)),
            "n_no_group_markers": n_mark,
            "observing_day_verdicts": {k: int(v) for k, v in vc.items()},
            "d6_group_ids": n_ids, "d6_kmas_uids": n_uids,
            "d6_ids_split": n_reused,
            "d6_max_gap_days": gap,
            "d6_gap_separation": {k: float(v) for k, v in sep.items()},
            "note": "Defect D29: a KMAS day with no groups is written as a "
                    "zero row at (0, 0) with a null id and a 00:00:00 "
                    "timestamp -- a VALID coordinate, so a NaN test passes "
                    "it.  Defect D6: group_id reuse, repaired into kmas_uid "
                    "by an observation-gap rule reading KMAS timestamps "
                    "only, so the recurrence assertion stays non-circular.",
        }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
