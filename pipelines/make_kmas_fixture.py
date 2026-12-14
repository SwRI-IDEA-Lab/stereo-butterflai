#!/usr/bin/env python
"""Extract the KMAS test fixture from the sunspot-homogenization output.

Two selections, deliberately:

  (1) 2012-06 -- the same month as the real EUV fixture frames, so the W6
      cross-link can be developed and tested without the sibling repo present.

  (2) Every row of a handful of group_ids that carry that repo's known defect
      F2: a group_id REUSED for physically distinct groups (414 group-days
      across 289 ids, 1.30%).  Daily counts are unaffected by it but LIFETIMES
      ARE (median obs_duration 11 d vs 5 d), and this project is about identity
      and lifetime, so the defect sits directly on our comparison axis.  W6(b)
      must repair or exclude these ids BEFORE building the recurrence linkage
      table, not after -- a reused id would otherwise be silently asserted to
      be a far-side survivor, which is exactly the claim the product makes.

      Including them gives that repair guard a POSITIVE test case from day one.
      Signature used here: a group_id whose observations span far longer than
      any physical group lives (e.g. KMAS_2012_354 appears in 2012-01 and again
      in 2012-12, a 345-day gap).
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from stereo_butterflai.config import load_config                   # noqa: E402

OUT = Path(__file__).resolve().parent.parent / "tests" / "fixtures" / "kmas_2012.csv"
SPAN_DAYS = 35      # longer than any physical group lifetime


def main() -> int:
    cfg = load_config()
    src = cfg.references["kmas_csv"]
    df = pd.read_csv(src)

    window = df[(df.year == 2012) & (df.month == 6)]

    yr = df[(df.year >= 2011) & (df.year <= 2014) & df.group_id.notna()]
    span = yr.groupby("group_id")["date_ord"].agg(lambda s: s.max() - s.min())
    bad_ids = sorted(span[span > SPAN_DAYS].index)
    defective = df[df.group_id.isin(bad_ids)]

    out = pd.concat([window, defective]).drop_duplicates().sort_values("date_ord")
    out.to_csv(OUT, index=False)

    print(f"source : {src}")
    print(f"         mtime {Path(src).stat().st_mtime:.0f}, {Path(src).stat().st_size} bytes")
    print(f"window : 2012-06, {len(window)} rows")
    print(f"F2 ids : {len(bad_ids)} with >{SPAN_DAYS} d span -> {len(defective)} rows")
    print(f"         {', '.join(map(str, bad_ids[:6]))}{' ...' if len(bad_ids) > 6 else ''}")
    print(f"wrote  : {OUT}  ({len(out)} rows, {OUT.stat().st_size} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
