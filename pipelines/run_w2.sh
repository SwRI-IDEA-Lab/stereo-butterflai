#!/usr/bin/env bash
# W2 end to end: kernels -> ephemeris + geometry cube -> PNG sample -> seams.
#
# ONE COMMAND BEFORE DISCONNECTING PRODUCES THE WHOLE W2 PRODUCT SET.
#
#   bash pipelines/run_w2.sh --detach     # start it and close the laptop
#   bash pipelines/run_w2.sh --status     # where did it get to
#
# Each stage is skipped if it is already complete, so re-running after any
# interruption finishes the job rather than starting over.  Nothing here
# depends on the editor, the SSH session or the conversation that started it.
#
# Verification is NOT in the chain: verify_w2.py reaches JPL Horizons, and a
# product must never be able to stall on a web service being down.  Run it
# afterwards, as often as you like.
set -euo pipefail

cd "$(dirname "$0")/.."
PY="${STEREO_BFLY_PYTHON:-python}"
LOGS="output/logs"
mkdir -p "$LOGS"

# Fail once, clearly, instead of once per stage with a traceback.  A detached
# chain that picks up the system python instead of the stereo-bfly env dies at
# the first import in every stage, hours later and in a log nobody is reading.
if ! "$PY" -c "import stereo_butterflai.config" >/dev/null 2>&1; then
  echo "error: '$PY' cannot import stereo_butterflai." >&2
  echo "       Run 'conda activate stereo-bfly' first, or set" >&2
  echo "       STEREO_BFLY_PYTHON to that environment's python." >&2
  exit 2
fi

case "${1:-}" in
  --status)
    $PY pipelines/fetch_kernels.py    --status || true
    echo
    $PY pipelines/build_geometry.py   --status || true
    echo
    $PY pipelines/fetch_png_sample.py --status || true
    echo
    $PY pipelines/measure_seams.py    --status || true
    exit 0
    ;;
  --detach)
    stamp=$(date -u +%Y%m%dT%H%M%SZ)
    log="$LOGS/w2_chain_${stamp}.log"
    ln -sfn "w2_chain_${stamp}.log" "$LOGS/w2_chain_latest.log"
    setsid nohup bash "$0" --run >>"$log" 2>&1 < /dev/null &
    echo "W2 chain detached: pid $!"
    echo "  log    $(pwd)/$log"
    echo "  follow tail -f $(pwd)/$LOGS/w2_chain_latest.log"
    echo "  check  bash pipelines/run_w2.sh --status"
    exit 0
    ;;
esac

echo "=== W2 chain starting $(date -u +%FT%TZ) ==="
echo "--- stage 1: SPICE kernels ---"
$PY pipelines/fetch_kernels.py
echo "--- stage 2: ephemeris + geometry cube ---"
$PY pipelines/build_geometry.py
echo "--- stage 3: PNG marker sample ---"
$PY pipelines/fetch_png_sample.py
echo "--- stage 4: seams and the Carrington convention ---"
$PY pipelines/measure_seams.py
echo "--- stage 5: figures ---"
$PY pipelines/make_w2_figures.py
echo "=== W2 chain complete $(date -u +%FT%TZ) ==="
