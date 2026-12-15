#!/usr/bin/env bash
# W3 end to end: CLV stack -> epsilon -> conditioned cube -> THE GATE.
#
# ONE COMMAND BEFORE DISCONNECTING PRODUCES THE WHOLE W3 PRODUCT SET.
#
#   bash pipelines/run_w3.sh --detach     # start it and close the laptop
#   bash pipelines/run_w3.sh --status     # where did it get to
#
# Every stage is resumable at frame granularity and is skipped if already
# complete, so re-running after any interruption finishes the job rather than
# starting over.  A hard kill costs the frame in flight and nothing else.
# Nothing here depends on the editor, the SSH session, or the conversation
# that started it.
#
# W3 IS THE PROJECT'S GATE.  Stage 4 decides whether Headline B (active
# longitudes) survives hazard H1, against a criterion pre-registered in
# config/project.yaml and hashed into the manifest BEFORE the stage was first
# run.  Do not edit preregistered.gate_max_sigma after seeing a result; the
# hash is the evidence that it was not.
#
# Verification is NOT in the chain: verify_w3.py is a cross-check, not a build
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
    $PY pipelines/measure_clv.py     --status || true
    echo
    $PY pipelines/condition_cube.py  --status || true
    echo
    $PY pipelines/test_h1.py         --status || true
    exit 0
    ;;
  --detach)
    stamp=$(date -u +%Y%m%dT%H%M%SZ)
    log="$LOGS/w3_chain_${stamp}.log"
    ln -sfn "w3_chain_${stamp}.log" "$LOGS/w3_chain_latest.log"
    setsid nohup bash "$0" --run >>"$log" 2>&1 < /dev/null &
    echo "W3 chain detached: pid $!"
    echo "  log    $(pwd)/$log"
    echo "  follow tail -f $(pwd)/$LOGS/w3_chain_latest.log"
    echo "  check  bash pipelines/run_w3.sh --status"
    exit 0
    ;;
esac

echo "=== W3 chain starting $(date -u +%FT%TZ) ==="
echo "--- stage 1: the centre-to-limb stack ---"
$PY pipelines/measure_clv.py
echo "--- stage 2: fit the efficiency field ---"
$PY pipelines/fit_efficiency.py
echo "--- stage 3: the conditioned cube ---"
$PY pipelines/condition_cube.py
echo "--- stage 4: THE GATE (hazard H1) ---"
$PY pipelines/test_h1.py
echo "--- stage 5: figures ---"
$PY pipelines/make_w3_figures.py
echo "=== W3 chain complete $(date -u +%FT%TZ) ==="
