#!/usr/bin/env bash
# W10 end to end: the denominator -> THE GATE -> the three rungs -> the two
# nulls -> the Earth-equivalent arm -> figures.
#
# ONE COMMAND BEFORE DISCONNECTING PRODUCES THE WHOLE W10 PRODUCT SET.
#
#   bash pipelines/run_w10.sh --detach     # start it and close the laptop
#   bash pipelines/run_w10.sh --status     # where did it get to
#
# Nothing here depends on the editor, the SSH session, or the conversation
# that started it (hard rule 9).
#
# ONE HASH, AND IT KEYS ON THE TRACKS.  Everything keys on
# `work_hash_survival()` -- SURVIVAL_SECTIONS, which is TRACK_SECTIONS plus
# the dotted leaf `preregistered.survival`.  **W10 reads no KMAS quantity at
# any point**: the far side is where Headline A lives and the sunspot record
# cannot reach it, so keying on CROSSLINK_SECTIONS would assert a dependency
# that does not exist (defect D23's converse).  verify_w10.py parses the
# sources to check it.
#
# THE ORDER IS NOT THE NUMBERING, AND THAT IS DELIBERATE.  Stage 3 -- the
# terminator gate -- runs SECOND, before the survival rates it guards.  If
# deaths are locked to Earth's terminator then Earth's viewpoint has leaked
# into the object definition and no rate is interpretable, so computing one
# first would mean reading a number that should never have been produced.
#
# THE GATE CAN HALT THE CHAIN, and it is allowed to.  It failed on the
# baseline set at 8-9 sigma and passed on the promoted one;
# `preregistered.survival.gate_verdict` records the PI's decision to move
# the headline to the set that passed, with `decided_after_the_gate: true`.
# `--ignore-gate` exists for re-running the later stages after that decision
# and prints a loud line saying what it is doing.  It does NOT change a
# threshold: `max_sigma` stays 3.0 and `config._validate` refuses any other
# value.
#
# Verification is NOT in the chain: verify_w10.py is a cross-check, not a
# build step, and the chain must never be able to stall on one.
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

IGNORE_GATE=0
for arg in "$@"; do
  [ "$arg" = "--ignore-gate" ] && IGNORE_GATE=1
done

case "${1:-}" in
  --status)
    echo "=== W10 chain status $(date -u +%FT%TZ) ==="
    $PY - <<'PYEOF' || true
import sys
sys.path.insert(0, "pipelines"); sys.path.insert(0, ".")
import pandas as pd
from _w10_common import (earth_equivalent_path, gate_path, headline_set,
                         nulls_path, passages_path, s3_calibration_path,
                         set_tag, survival_clean_path, survival_path,
                         work_hash_survival)
print(f"work hash    {work_hash_survival()[:16]}")
print(f"headline set {set_tag(headline_set())}")
for name, p, cols in (
        ("passages",        passages_path(),        ["set_tag", "policy"]),
        ("terminator gate", gate_path(),            ["set_tag"]),
        ("survival (full)", survival_path(),        ["set_tag", "policy"]),
        ("survival (clean)", survival_clean_path(), ["policy"]),
        ("S3 calibration",  s3_calibration_path(),  None),
        ("nulls",           nulls_path(),           None),
        ("earth-equivalent", earth_equivalent_path(), None)):
    if not p.exists():
        print(f"  {name:18s} not built yet")
        continue
    d = pd.read_parquet(p)
    extra = ""
    if cols:
        extra = "  " + ", ".join(f"{c}={d[c].nunique()}" for c in cols
                                 if c in d.columns)
    print(f"  {name:18s} {len(d):>9,} rows{extra}")
if gate_path().exists():
    g = pd.read_parquet(gate_path())
    for tag, s in g.groupby("set_tag")["passes"]:
        print(f"  GATE {tag:34s} {'PASS' if s.all() else 'FAIL'}")
PYEOF
    exit 0
    ;;
  --detach)
    stamp=$(date -u +%Y%m%dT%H%M%SZ)
    log="$LOGS/w10_chain_${stamp}.log"
    ln -sfn "w10_chain_${stamp}.log" "$LOGS/w10_chain_latest.log"
    setsid nohup bash "$0" --run "${@:2}" >>"$log" 2>&1 < /dev/null &
    echo "W10 chain detached: pid $!"
    echo "  log    $(pwd)/$log"
    echo "  follow tail -f $(pwd)/$LOGS/w10_chain_latest.log"
    echo "  check  bash pipelines/run_w10.sh --status"
    exit 0
    ;;
esac

echo "=== W10 chain starting $(date -u +%FT%TZ) ==="
echo "--- stage 1: THE DENOMINATOR -- every Earth-blind passage ENTERED ---"
$PY pipelines/build_passages.py

echo "--- stage 3: THE TERMINATOR GATE (second on purpose; it can halt) ---"
if $PY pipelines/test_terminator_gate.py; then
  echo "    gate passed on every measured cell"
else
  if [ "$IGNORE_GATE" = "1" ]; then
    echo "    *** THE GATE FAILED, and --ignore-gate was passed."
    echo "    *** Continuing is ONLY defensible because the headline set is"
    echo "    *** read from preregistered.survival.gate_verdict, which"
    echo "    *** records the PI's decision and the date it was taken."
    echo "    *** NO THRESHOLD HAS BEEN CHANGED: max_sigma is still 3.0."
  else
    echo "    *** THE GATE FAILED and the chain stops here, as registered."
    echo "    *** Read the verdict, decide, record the decision in"
    echo "    *** preregistered.survival.gate_verdict, and re-run with"
    echo "    *** --ignore-gate.  Do NOT edit max_sigma."
    exit 1
  fi
fi

echo "--- stage 2: the three survival rungs, purity, the qualifier surface ---"
$PY pipelines/measure_survival.py
echo "--- stage 4: the tracker ladder and the chance null, H0-validated ---"
$PY pipelines/test_survival_nulls.py
echo "--- stage 5: what an Earth-only catalogue would have recorded ---"
$PY pipelines/measure_earth_equivalent.py
echo "--- stage 6: figures ---"
$PY pipelines/make_w10_figures.py
echo "=== W10 chain complete $(date -u +%FT%TZ) ==="
