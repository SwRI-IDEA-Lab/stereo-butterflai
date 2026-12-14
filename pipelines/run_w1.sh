#!/usr/bin/env bash
# W1 end to end: mirror -> verify -> ingest -> figures.
#
# ONE COMMAND BEFORE DISCONNECTING PRODUCES THE WHOLE W1 PRODUCT SET.
#
#   bash pipelines/run_w1.sh --detach     # start it and close the laptop
#   bash pipelines/run_w1.sh --status     # where did it get to
#
# Each stage is skipped if it is already complete, so re-running after any
# interruption finishes the job rather than starting over.  Nothing here
# depends on the editor, the SSH session or the conversation that started it.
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
    $PY pipelines/harvest_fits.py --status || true
    echo
    $PY pipelines/ingest_cube.py  --status || true
    exit 0
    ;;
  --detach)
    stamp=$(date -u +%Y%m%dT%H%M%SZ)
    log="$LOGS/w1_chain_${stamp}.log"
    ln -sfn "w1_chain_${stamp}.log" "$LOGS/w1_chain_latest.log"
    setsid nohup bash "$0" --run >>"$log" 2>&1 < /dev/null &
    echo "W1 chain detached: pid $!"
    echo "  log    $(pwd)/$log"
    echo "  follow tail -f $(pwd)/$LOGS/w1_chain_latest.log"
    echo "  check  bash pipelines/run_w1.sh --status"
    exit 0
    ;;
esac

echo "=== W1 chain starting $(date -u +%FT%TZ) ==="
echo "--- stage 1: mirror ---"
$PY pipelines/harvest_fits.py
echo "--- stage 2: verify ---"
$PY pipelines/harvest_fits.py --verify
echo "--- stage 3: ingest ---"
$PY pipelines/ingest_cube.py
echo "--- stage 4: figures ---"
$PY pipelines/make_w1_figures.py
echo "=== W1 chain complete $(date -u +%FT%TZ) ==="
