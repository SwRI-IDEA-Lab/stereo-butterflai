#!/usr/bin/env bash
# W4 end to end: conditioned_q cubes -> detection -> catalogue -> KMAS recall
# -> the gated upgrade -> figures.
#
# ONE COMMAND BEFORE DISCONNECTING PRODUCES THE WHOLE W4 PRODUCT SET.
#
#   bash pipelines/run_w4.sh --detach     # start it and close the laptop
#   bash pipelines/run_w4.sh --status     # where did it get to
#
# Every stage is resumable at frame granularity and is skipped if already
# complete, so re-running after any interruption finishes the job rather than
# starting over.  A hard kill costs the frame in flight and nothing else.
# Nothing here depends on the editor, the SSH session, or the conversation
# that started it (hard rule 9).
#
# TWO HASHES, ON PURPOSE.  The cube stage keys on W3b's `work_hash_q` because
# it materialises `conditioned_frame_q` and reads nothing in `detect:`; the
# detection and benchmark stages key on `work_hash_w4` because they do read
# the ladder.  So editing the ladder re-runs detection WITHOUT rebuilding the
# cubes, and re-fitting epsilon rebuilds everything.  That is hard rule 12
# applied per stage rather than per workstream.
#
# THE BASELINE'S GATE IS NOT RE-RUN HERE, AND THE UPGRADE'S IS.  W3b's verdict
# transfers to this catalogue because stage 2 is literally the detector the
# gate scored -- a claim verify_w4.py check 7 proves against W3b's own object
# shards rather than asserting.  Stage 5 scores the ONE pre-registered
# alternative detector through the SAME unchanged criterion, and its
# pre-registered promotion rule decides which detector W5 inherits.  It runs
# LAST among the measuring stages, after the catalogue exists, so that it
# cannot be mistaken for something the catalogue depends on: whichever way it
# goes, stages 1-4 are already the product of record.
#
# KMAS SELECTS NOTHING.  Stage 4 measures near-side RECALL and cannot move the
# operating point: the primary cell was pre-registered by gate margin before
# any recall number existed (decision D4, hard rule 8).  It runs last so that
# ordering is visible, and it reads the cube rather than the catalogue so it
# has no path back into one.
#
# Verification is NOT in the chain: verify_w4.py is a cross-check, not a build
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
    echo "=== W4 chain status $(date -u +%FT%TZ) ==="
    echo
    echo "--- stage 1a: the conditioned_q cube, parity (primary) ---"
    $PY pipelines/condition_cube_q.py --split parity --status || true
    echo
    echo "--- stage 1b: the conditioned_q cube, all (robustness) ---"
    $PY pipelines/condition_cube_q.py --split all    --status || true
    echo
    echo "--- stage 2: detection at all six ladder cells ---"
    $PY pipelines/detect_frames.py    --split parity --status || true
    echo
    echo "--- stage 4: KMAS near-side recall (recall only) ---"
    $PY pipelines/benchmark_kmas.py   --split parity --status || true
    echo
    echo "--- stage 5: the gated upgrade (adaptive mu + k*sigma) ---"
    $PY pipelines/test_h1_upgrade.py  --status || true
    echo
    echo "--- promotion: detection under the PROMOTED adaptive detector ---"
    $PY pipelines/detect_frames.py --detector adaptive --split parity --status || true
    echo
    echo "--- promotion: KMAS recall for the PROMOTED detector ---"
    $PY pipelines/benchmark_kmas.py --detector adaptive --split parity --status || true
    echo
    # Stage 3 has no runner state of its own: it is a single assembling pass
    # over stage 2's shards, so its status IS whether its output exists and
    # how it compares with the shard count.
    echo "--- stage 3: the catalogue ---"
    $PY - <<'PYEOF' || true
import sys, pathlib
sys.path.insert(0, "pipelines"); sys.path.insert(0, ".")
from _w4_common import catalog_dir, object_shard_dir
cat = catalog_dir() / "detections_w4_parity.parquet"
shards = len(list(object_shard_dir().glob("obj_parity_*.parquet")))
if cat.exists():
    import pandas as pd
    d = pd.read_parquet(cat, columns=["frame_index"])
    print(f"catalogue: {cat}")
    print(f"  {len(d)} rows over {d.frame_index.nunique()} frames "
          f"({shards} shards on disk)")
    if d.frame_index.nunique() != shards:
        print("  NOTE: fewer frames than shards -- rebuild to pick the rest up")
else:
    print(f"catalogue: not built yet ({shards} shards on disk)")

# The PROMOTED catalogue sits beside the baseline, never over it.  Both are
# reported, because `keep_baseline_catalogue` is a property of the product
# and --status is where you would notice it stopped being true.
pcat = catalog_dir() / "detections_w4_adaptive_parity.parquet"
pshards = len(list(object_shard_dir().glob("obj_adaptive_parity_*.parquet")))
if pcat.exists():
    import pandas as pd
    a = pd.read_parquet(pcat, columns=["frame_index"])
    print(f"promoted catalogue: {pcat}")
    print(f"  {len(a)} rows over {a.frame_index.nunique()} frames "
          f"({pshards} shards on disk)")
else:
    print(f"promoted catalogue: not built yet ({pshards} shards on disk)")
PYEOF
    exit 0
    ;;
  --promote)
    # The PROMOTION chain: re-detect under the adaptive detector that stage 5's
    # pre-registered rule promoted, and assemble its catalogue BESIDE the
    # baseline's -- never over it (`keep_baseline_catalogue`, validated true).
    shift || true
    if [ "${1:-}" = "--detach" ]; then
      stamp=$(date -u +%Y%m%dT%H%M%SZ)
      log="$LOGS/w4_promote_${stamp}.log"
      ln -sfn "w4_promote_${stamp}.log" "$LOGS/w4_promote_latest.log"
      setsid nohup bash "$0" --promote >>"$log" 2>&1 < /dev/null &
      echo "W4 promotion chain detached: pid $!"
      echo "  log    $(pwd)/$log"
      echo "  follow tail -f $(pwd)/$LOGS/w4_promote_latest.log"
      echo "  check  bash pipelines/run_w4.sh --status"
      exit 0
    fi
    echo "=== W4 promotion chain starting $(date -u +%FT%TZ) ==="
    echo "--- stage 2': detection, adaptive detector, six k cells ---"
    $PY pipelines/detect_frames.py   --detector adaptive --split parity
    echo "--- stage 3': the promoted catalogue ---"
    $PY pipelines/build_catalogue.py --detector adaptive --split parity
    # Recall is a property of ONE detector.  The baseline's curve does NOT
    # describe this catalogue, so the promoted one measures its own -- beside
    # the baseline's table, never over it.
    echo "--- stage 4': KMAS recall for the promoted detector (recall only) ---"
    $PY pipelines/benchmark_kmas.py  --detector adaptive --split parity
    echo "--- figures ---"
    $PY pipelines/make_w4_figures.py
    echo "=== W4 promotion chain complete $(date -u +%FT%TZ) ==="
    exit 0
    ;;
  --detach)
    stamp=$(date -u +%Y%m%dT%H%M%SZ)
    log="$LOGS/w4_chain_${stamp}.log"
    ln -sfn "w4_chain_${stamp}.log" "$LOGS/w4_chain_latest.log"
    setsid nohup bash "$0" --run >>"$log" 2>&1 < /dev/null &
    echo "W4 chain detached: pid $!"
    echo "  log    $(pwd)/$log"
    echo "  follow tail -f $(pwd)/$LOGS/w4_chain_latest.log"
    echo "  check  bash pipelines/run_w4.sh --status"
    exit 0
    ;;
esac

echo "=== W4 chain starting $(date -u +%FT%TZ) ==="
echo "--- stage 1a: the conditioned_q cube, parity (primary) ---"
$PY pipelines/condition_cube_q.py --split parity
echo "--- stage 1b: the conditioned_q cube, all (robustness) ---"
$PY pipelines/condition_cube_q.py --split all
echo "--- stage 2: detection at all six ladder cells ---"
$PY pipelines/detect_frames.py    --split parity
echo "--- stage 3: the catalogue ---"
$PY pipelines/build_catalogue.py  --split parity
echo "--- stage 4: KMAS near-side recall (recall only; selects nothing) ---"
$PY pipelines/benchmark_kmas.py   --split parity
echo "--- stage 5: the gated upgrade, and its pre-registered promotion rule ---"
$PY pipelines/test_h1_upgrade.py
echo "--- stage 6: figures ---"
$PY pipelines/make_w4_figures.py
echo "=== W4 chain complete $(date -u +%FT%TZ) ==="
