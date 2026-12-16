#!/usr/bin/env bash
# W5 end to end: label cubes -> lineage -> tracks -> drift -> event longitudes
# -> lineage scores.
#
# ONE COMMAND BEFORE DISCONNECTING PRODUCES THE WHOLE W5 PRODUCT SET.
#
#   bash pipelines/run_w5.sh --detach     # start it and close the laptop
#   bash pipelines/run_w5.sh --status     # where did it get to
#
# Every stage is resumable -- stage 1 at frame granularity, stage 2 at track-set
# granularity -- and is skipped if already complete, so re-running after any
# interruption finishes the job rather than starting over.  Nothing here depends
# on the editor, the SSH session, or the conversation that started it (rule 9).
#
# TWO HASHES, ON PURPOSE, AND THE SPLIT IS THE POINT.  Stage 1 keys on W4's
# `work_hash_for(detector)`, because a label map is W4's detector re-run and
# reads NOTHING in `preregistered.tracker`.  Stages 2+ key on
# `work_hash_track()`.  So editing the gap horizon re-runs the lineage over
# 2446 label maps it does not rebuild; re-deciding the ladder rebuilds both.
# Keying stage 1 on the tracker hash would be defect D23 exactly: a stage
# keyed on sections it does not read, reporting correct products as missing.
#
# THE TWO DETECTORS ARE NOT SYMMETRIC, AND THE ORDERING SHOWS IT.  The baseline
# is the product of record (PI decision 2026-12-16, `preregistered.tracking`),
# so it is built first and alone; the promoted adaptive catalogue is tracked
# afterwards and labelled `diagnostic` in every row it produces.  Stage 1b can
# be skipped entirely and the product still exists.
#
# STAGE 5 IS NOT A GATE.  It measures whether the TRACKER's own events are
# locked to the observers -- W5's exposure to hazard H1, which nothing upstream
# looked at.  The pre-registered gate was scored on detection counts and its
# verdict is settled; re-scoring a different quantity against `gate_max_sigma`
# would be a second bite at a pre-registered criterion (conventions S9).  It
# reports sigma beside the measurement and decides nothing.
#
# Verification is NOT in the chain: verify_w5.py is a cross-check, not a build
# step, and the chain must never be able to stall on one.
set -euo pipefail

cd "$(dirname "$0")/.."
PY="${STEREO_BFLY_PYTHON:-python}"
LOGS="output/logs"
mkdir -p "$LOGS"

# Fail once, clearly, instead of once per stage with a traceback.
if ! "$PY" -c "import stereo_butterflai.config" >/dev/null 2>&1; then
  echo "error: '$PY' cannot import stereo_butterflai." >&2
  echo "       Run 'conda activate stereo-bfly' first, or set" >&2
  echo "       STEREO_BFLY_PYTHON to that environment's python." >&2
  exit 2
fi

case "${1:-}" in
  --status)
    echo "=== W5 chain status $(date -u +%FT%TZ) ==="
    echo
    echo "--- stage 1a: label cube, BASELINE detector (the product) ---"
    $PY pipelines/build_label_cube.py --detector baseline --status || true
    echo
    echo "--- stage 1b: label cube, promoted ADAPTIVE detector (diagnostic) ---"
    $PY pipelines/build_label_cube.py --detector adaptive --status || true
    echo
    echo "--- stage 2: the lineage graph, per track set ---"
    $PY pipelines/track_objects.py --status || true
    echo
    # Stages 3-6 have no runner state of their own: each is a single
    # assembling pass over stage 2's shards, so its status IS whether its
    # output exists and what is in it.
    echo "--- stages 3-6: the assembled products ---"
    $PY - <<'PYEOF' || true
import sys
sys.path.insert(0, "pipelines"); sys.path.insert(0, ".")
import pandas as pd
from _w5_common import (blending_path, drift_path, drift_profile_path,
                        event_profile_path, events_path, nodes_path,
                        edges_path, scores_path, tracks_path, track_sets)
print(f"track sets planned: {len(track_sets())}")
for name, p, cols in (
        ("lineage nodes", nodes_path(),  ["set_tag"]),
        ("lineage edges", edges_path(),  ["set_tag"]),
        ("tracks",        tracks_path(), ["set_tag", "policy"]),
        ("drift",         drift_path(),  ["set_tag"]),
        ("drift profile", drift_profile_path(), None),
        ("event longitudes", events_path(), None),
        ("event profiles", event_profile_path(), None),
        ("lineage scores", scores_path(), None),
        ("blending in track space", blending_path(), None)):
    if not p.exists():
        print(f"  {name:24s} not built yet")
        continue
    d = pd.read_parquet(p)
    extra = ""
    if cols:
        extra = "  " + ", ".join(f"{c}={d[c].nunique()}" for c in cols
                                 if c in d.columns)
    print(f"  {name:24s} {len(d):>9,} rows{extra}")
PYEOF
    exit 0
    ;;
  --detach)
    stamp=$(date -u +%Y%m%dT%H%M%SZ)
    log="$LOGS/w5_chain_${stamp}.log"
    ln -sfn "w5_chain_${stamp}.log" "$LOGS/w5_chain_latest.log"
    setsid nohup bash "$0" --run >>"$log" 2>&1 < /dev/null &
    echo "W5 chain detached: pid $!"
    echo "  log    $(pwd)/$log"
    echo "  follow tail -f $(pwd)/$LOGS/w5_chain_latest.log"
    echo "  check  bash pipelines/run_w5.sh --status"
    exit 0
    ;;
esac

echo "=== W5 chain starting $(date -u +%FT%TZ) ==="
echo "--- stage 1a: label cube, BASELINE detector (five licensed cells) ---"
$PY pipelines/build_label_cube.py --detector baseline
echo "--- stage 1b: label cube, promoted ADAPTIVE detector (six k cells) ---"
$PY pipelines/build_label_cube.py --detector adaptive
echo "--- stage 2: association and the lineage graph, 18 track sets ---"
$PY pipelines/track_objects.py
echo "--- stage 3: tracks, under BOTH identity policies ---"
$PY pipelines/build_tracks.py
echo "--- stage 4: measured drift -- an OUTPUT, never fed back (rule 7) ---"
$PY pipelines/measure_track_drift.py
echo "--- stage 5: what the tracker's events are locked to (NOT a gate) ---"
$PY pipelines/measure_track_events.py
echo "--- stage 6: is the lineage any good ---"
$PY pipelines/score_lineage.py
echo "--- stage 7: figures ---"
$PY pipelines/make_w5_figures.py
echo "=== W5 chain complete $(date -u +%FT%TZ) ==="
