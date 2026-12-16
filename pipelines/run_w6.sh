#!/usr/bin/env bash
# W6 end to end: repair KMAS -> cross-link -> recurrence -> score -> leakage
# -> the mu-corrected drift profile -> figures.
#
# ONE COMMAND BEFORE DISCONNECTING PRODUCES THE WHOLE W6 PRODUCT SET.
#
#   bash pipelines/run_w6.sh --detach     # start it and close the laptop
#   bash pipelines/run_w6.sh --status     # where did it get to
#
# Stage 2 is resumable at track-set granularity and is skipped if already
# complete; the rest are single assembling passes over its shards.  Nothing
# here depends on the editor, the SSH session, or the conversation that
# started it (hard rule 9).
#
# ONE HASH, AND IT IS W6's OWN.  Everything keys on `work_hash_crosslink()`
# -- CROSSLINK_SECTIONS, which is TRACK_SECTIONS plus
# `preregistered.crosslink`.  Two properties, both checked by verify_w6.py:
# re-deciding what or how W5 tracks restamps W6 (W6 reads the tracks, so a
# narrower key would be the converse of defect D23); and editing a cross-link
# rule restamps W6 and nothing else -- not the 18 track sets, not W4's 2446
# shards, not the gate verdict.
#
# ORDER MATTERS ONCE, AND ONLY ONCE.  Stage 1 must precede stage 2, because
# the D6 repair must happen BEFORE linkage carries identity, not after
# (OUTLINE section 0).  Everything after stage 2 reads its output.
#
# NOTHING HERE IS A GATE.  W6 has none.  Stage 5 measures the score's
# exposure to hazard H1 and reports `decides = False` on every row: the
# pre-registered gate was scored on detection counts and its verdict is
# settled, and re-scoring a different quantity against `gate_max_sigma` would
# be a second bite at a pre-registered criterion (conventions section 9).
#
# Verification is NOT in the chain: verify_w6.py is a cross-check, not a build
# step, and the chain must never be able to stall on one.
set -euo pipefail

cd "$(dirname "$0")/.."
PY="${STEREO_BFLY_PYTHON:-python}"
LOGS="output/logs"
mkdir -p "$LOGS"

if ! "$PY" -c "import stereo_butterflai.config" >/dev/null 2>&1; then
  echo "error: '$PY' cannot import stereo_butterflai." >&2
  echo "       Run 'conda activate stereo-bfly' first, or set" >&2
  echo "       STEREO_BFLY_PYTHON to that environment's python." >&2
  exit 2
fi

case "${1:-}" in
  --status)
    echo "=== W6 chain status $(date -u +%FT%TZ) ==="
    echo
    echo "--- stage 2: the cross-link, per track set ---"
    $PY pipelines/crosslink_tracks.py --status || true
    echo
    echo "--- stages 1, 3-6: the assembled products ---"
    $PY - <<'PYEOF' || true
import sys
sys.path.insert(0, "pipelines"); sys.path.insert(0, ".")
import pandas as pd
from _w6_common import (calibration_path, crosslink_sets, drift_corrected_path,
                        drift_mu_path, kmas_clean_path, leakage_path,
                        leakage_profile_path, links_path, observing_days_path,
                        recurrence_clean_path, recurrence_path, score_path,
                        separation_path)
print(f"track sets to cross-link: {len(crosslink_sets())}")
for name, p, cols in (
        ("KMAS repaired",     kmas_clean_path(),        ["kmas_uid"]),
        ("observing days",    observing_days_path(),    ["verdict"]),
        ("cross-link",        links_path(),             ["set_tag"]),
        ("recurrence (full)", recurrence_path(),        ["policy"]),
        ("recurrence (clean)", recurrence_clean_path(), ["policy"]),
        ("sunspot score",     score_path(),             ["policy"]),
        ("score calibration", calibration_path(),       None),
        ("score leakage",     leakage_path(),           None),
        ("leakage profile",   leakage_profile_path(),   None),
        ("mu correction",     drift_mu_path(),          None),
        ("corrected profile", drift_corrected_path(),   None),
        ("law separation",    separation_path(),        None)):
    if not p.exists():
        print(f"  {name:20s} not built yet")
        continue
    d = pd.read_parquet(p)
    extra = ""
    if cols:
        extra = "  " + ", ".join(f"{c}={d[c].nunique()}" for c in cols
                                 if c in d.columns)
    print(f"  {name:20s} {len(d):>9,} rows{extra}")
PYEOF
    exit 0
    ;;
  --detach)
    stamp=$(date -u +%Y%m%dT%H%M%SZ)
    log="$LOGS/w6_chain_${stamp}.log"
    ln -sfn "w6_chain_${stamp}.log" "$LOGS/w6_chain_latest.log"
    setsid nohup bash "$0" --run >>"$log" 2>&1 < /dev/null &
    echo "W6 chain detached: pid $!"
    echo "  log    $(pwd)/$log"
    echo "  follow tail -f $(pwd)/$LOGS/w6_chain_latest.log"
    echo "  check  bash pipelines/run_w6.sh --status"
    exit 0
    ;;
esac

echo "=== W6 chain starting $(date -u +%FT%TZ) ==="
echo "--- stage 1: KMAS repaired -- D29 markers, the exposure record, D6 ---"
$PY pipelines/repair_kmas.py
echo "--- stage 2: group-days -> tracks, by footprint containment ---"
$PY pipelines/crosslink_tracks.py
echo "--- stage 3: the recurrence linkage table (the standalone product) ---"
$PY pipelines/build_recurrence_table.py
echo "--- stage 4: the sunspot-likelihood score (a covariate, never a cut) ---"
$PY pipelines/fit_sunspot_score.py
echo "--- stage 5: the three mandatory mitigations -- NOT a gate ---"
$PY pipelines/test_score_leakage.py
echo "--- stage 6: the emission-angle systematic, removed ---"
$PY pipelines/correct_drift_mu.py
echo "--- stage 7: figures ---"
$PY pipelines/make_w6_figures.py
echo "=== W6 chain complete $(date -u +%FT%TZ) ==="
