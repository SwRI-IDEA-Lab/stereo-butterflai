#!/usr/bin/env python
"""W6 stage 3: the KMAS recurrence linkage table -- the standalone product.

**What it asserts.**  KMAS, like Greenwich and Debrecen, mints a NEW
identifier for a region that survives a far-side passage.  Our EUV tracking
watches that passage.  So for two KMAS identities linked to the same
continuously tracked EUV object one or more rotations apart, we can assert
they are the **same physical region** -- and emit the recurrence flag
ButterflAI 2.0's longitude report named as the missing piece:

    "Separating the two readings needs the area record, the polarity record,
     an explicit recurrence flag, or a lifetime criterion -- none of which the
     composite carries."

It repairs a defect in someone else's catalogue rather than only adding one
beside it, which is why OUTLINE calls it the project's most portable single
deliverable.

**IT IS NOT A SURVIVAL RATE.**  A link exists only where identity ALREADY
carried; a region whose identity breaks at the limb contributes no link at
all, exactly as it contributes no transit.  That is defect **D26**'s shape
(W5 report section 6), it is validated in the config
(``recurrence.is_survival_statistic: false``), refused by the schema, and
stated here.  A real denominator is a pre-registration decision and OUTLINE
assigns the Headline A claim to W10.

**Both identity policies, always** (hazard H3).  ``strict`` and
``dominant_parent`` differ by a factor 5.4 in the longest lifetime they
produce, so an assertion made under one alone would put a free parameter under
a published data product.

**Purity, and the published subset** (PI decision Q1, 2026-12-16).  Under
``dominant_parent`` the longest track runs 303.5 days and is a blended
COMPLEX, not a region; left alone it would assert that dozens of unrelated
groups are one.  Every row carries ``purity`` -- the largest number of
distinct KMAS identities the track held at ONE EPOCH -- and the published
product is the ``clean`` subset, purity == 1, named in the pre-registration
BEFORE the run.  The full table stays on disk, because deleting the rows the
restriction removes would make the restriction invisible.

    python pipelines/build_recurrence_table.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from stereo_butterflai import grid                                      # noqa: E402
from stereo_butterflai.catalog import recurrence_schema as RS           # noqa: E402
from stereo_butterflai.crosslink import recurrence as REC               # noqa: E402
from stereo_butterflai.io import tables                                 # noqa: E402
from stereo_butterflai.provenance import build_manifest, write_manifest # noqa: E402

from _w3_common import science_frames                                   # noqa: E402
from _w5_common import nodes_path, set_tag                              # noqa: E402
from _w6_common import (crosslink, crosslink_sets, links_path,          # noqa: E402
                        primary_crosslink_set, recurrence_clean_path,
                        recurrence_path, work_hash_crosslink, xl_dir)
from build_tracks import l0_per_position                                # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.parse_args()

    xl = crosslink()
    rec_cfg = xl["recurrence"]
    whash = work_hash_crosslink()
    policies = list(rec_cfg["policies"])
    min_rot = int(rec_cfg["min_rotations_apart"])
    half = float(xl["near_side_half_angle_deg"])

    frames = science_frames().reset_index(drop=True)[["frame_index", "t_obs"]]
    l0 = l0_per_position(frames)

    links_all = pd.read_parquet(links_path())
    nodes_all = pd.read_parquet(nodes_path())
    print("W6 stage 3: the KMAS recurrence linkage table")
    print(f"  work hash  {whash[:16]}")
    print(f"  policies   {policies}   (BOTH, always -- hazard H3)")
    print(f"  rule       two distinct kmas_uids in one track, >= {min_rot} "
          f"rotation apart")
    print(f"  published  the `clean` subset, purity == 1, named BEFORE the run")
    print(f"  {len(links_all)} cross-link rows over "
          f"{links_all['set_tag'].nunique()} track sets")

    out = []
    for ts in crosslink_sets():
        tag = set_tag(ts)
        sub = links_all.loc[links_all["set_tag"] == tag]
        if not len(sub):
            continue
        nodes = nodes_all.loc[nodes_all["set_tag"] == tag]
        # near_side is computed HERE from our own geometry, not read from a
        # column: the node table does not carry one, and taking it from
        # KMAS's dist_center would break hard rule 11.
        nl0 = l0[nodes["pos"].to_numpy(dtype=int)]
        nodes = nodes.assign(near_side=np.abs(grid.lon_delta(
            nodes["lon"].to_numpy(dtype=float), nl0)) <= half)
        meta = {"set_tag": tag, "detector": ts["detector"],
                "rung": float(ts["rung"]),
                "min_area_deg2": float(ts["min_area_deg2"])}
        for pol in policies:
            r = REC.assert_links(sub, nodes, policy=pol,
                                 min_rotations_apart=min_rot, set_meta=meta)
            if len(r):
                out.append(r)
        if out:
            n = sum(len(x) for x in out)
            print(f"    {tag:42s} running total {n} assertions")

    full = (pd.concat(out, ignore_index=True) if out
            else pd.DataFrame(columns=list(REC.RECURRENCE_COLUMNS)))

    RS.validate(full, policies=policies, min_rotations_apart=min_rot,
                keep_full_table=bool(rec_cfg["keep_full_table"]))
    tables.write_table(full, recurrence_path())
    clean = full.loc[full["clean"].astype(bool)] if len(full) else full
    tables.write_table(clean, recurrence_clean_path())

    print(f"\n  {len(full)} assertions in the FULL table -> {recurrence_path()}")
    print(f"  {len(clean)} in the PUBLISHED clean subset -> "
          f"{recurrence_clean_path()}")

    if len(full):
        print("\n  by policy and purity:")
        print(f"    {'policy':18s} {'all':>7s} {'clean':>7s} "
              f"{'reused-id':>10s} {'median rot':>11s}")
        for pol in policies:
            g = full.loc[full["policy"] == pol]
            gc = g.loc[g["clean"].astype(bool)]
            med = float(gc["rotations_apart"].median()) if len(gc) else np.nan
            print(f"    {pol:18s} {len(g):7d} {len(gc):7d} "
                  f"{int(g['either_id_reused'].sum()):10d} {med:11.2f}")

        prim = set_tag(primary_crosslink_set())
        pr = full.loc[full["set_tag"] == prim]
        print(f"\n  the PRODUCT track set ({prim}):")
        for pol in policies:
            g = pr.loc[pr["policy"] == pol]
            gc = g.loc[g["clean"].astype(bool)]
            print(f"    {pol:18s} {len(g):4d} assertions, {len(gc):4d} clean, "
                  f"{int(gc['n_far_side_nodes_between'].gt(0).sum())} with "
                  f"far-side nodes between the sightings")
        print("\n  REPORTED WITH AND WITHOUT THE D6-REPAIRED IDS, because the")
        print("  defect sits exactly on this axis:")
        for pol in policies:
            g = full.loc[(full["policy"] == pol) & full["clean"].astype(bool)]
            print(f"    {pol:18s} {len(g):4d} clean, "
                  f"{int((~g['either_id_reused']).sum()):4d} involving no "
                  f"repaired id")
        print("\n  purity distribution (a track holding >= 2 KMAS identities")
        print("  AT ONE EPOCH is a blended envelope, not a region):")
        vc = full["purity"].value_counts().sort_index()
        for k, v in vc.items():
            print(f"    purity {int(k):3d}   {int(v):6d} assertions"
                  + ("   <- PUBLISHED" if int(k) == 1 else ""))
        print("\n  THE LOCAL ALTERNATIVE, reported and deciding nothing.")
        print("  `purity_local` counts identities only BETWEEN the two")
        print("  sightings: a track can be blended in a month that has")
        print("  nothing to do with the pair being asserted about.  Adopting")
        print("  it AFTER seeing how few the pre-registered rule publishes")
        print("  would be choosing a looser rule from its answer, which is")
        print("  the move the pre-registration exists to prevent.  Switching")
        print("  is a re-registration and the PI's.")
        for pol in policies:
            g = full.loc[full["policy"] == pol]
            print(f"    {pol:18s} pre-registered clean "
                  f"{int(g['clean'].sum()):5d}   local-clean "
                  f"{int(g['clean_local'].sum()):5d}")
    else:
        print("\n  THE TABLE IS EMPTY, AND THAT IS A RESULT.")
        print("  48 rotations is thin, and only a track that both carries a")
        print("  sunspot group and survives a rotation can contribute.  An")
        print("  empty product is reported as one; it is not a reason to")
        print("  loosen a pre-registered rule.")

    print("\n  NOT A SURVIVAL RATE.  A link exists only where identity")
    print("  ALREADY carried across the passage, so the failures produce no")
    print("  link at all -- defect D26's shape exactly (W5 report section 6).")

    write_manifest(xl_dir() / "kmas_recurrence_w6.manifest.json",
                   build_manifest(
        step="W6", inputs=[links_path()],
        outputs=[recurrence_path(), recurrence_clean_path()],
        params={"crosslink_section_hash": whash,
                "n_assertions_full": int(len(full)),
                "n_assertions_clean": int(len(clean)),
                "policies": policies, "min_rotations_apart": min_rot,
                "published_subset": str(rec_cfg["published_subset"]),
                "is_survival_statistic": False,
                "note": "Two KMAS identities inside one EUV track at least "
                        "one rotation apart are asserted to be the same "
                        "physical region.  NOT a survival rate: a link exists "
                        "only where identity already carried (defect D26).  "
                        "Published subset is purity == 1, named in the "
                        "pre-registration before the run; the full table is "
                        "kept so the restriction stays auditable."}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
