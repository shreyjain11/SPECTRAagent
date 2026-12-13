#!/usr/bin/env bash
# Replay from a fresh copy of scripts/ and spec/. No model training.
set -euo pipefail
cd "$(dirname "$0")/.."
: "${PIE_ASSETS:?Set PIE_ASSETS to the asset directory}"
: "${PIE_WORK:?Set PIE_WORK to the private cache directory}"
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$PIE_ASSETS/upstream/src:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=4
mkdir -p evidence figures results notebooks
run_audit_script() {
  local limit="$1"
  shift
  local entry="$1"
  shift
  timeout "$limit" python -u "scripts/$entry" "$@"
}
case "$1" in
  prepare)
    test ! -f results/scores_A.csv
    run_audit_script 1800 fetch.py base
    run_audit_script 1800 tokens.py
    run_audit_script 1200 depth.py A
    run_audit_script 600 binding.py A
    run_audit_script 600 panel.py A
    run_audit_script 60 freeze.py A
    ;;
  predict-A)
    run_audit_script 300 inference.py A probe 8
    run_audit_script 1200 inference.py A full 8
    ;;
  prepare-C)
    run_audit_script 600 score.py A
    run_audit_script 600 statistics_audit.py A
    run_audit_script 600 binding.py A final
    run_audit_script 300 fetch.py Bmeta
    run_audit_script 600 binding.py B
    run_audit_script 600 panel.py B
    run_audit_script 180 lineage.py
    run_audit_script 2700 gwps_fetch.py
    run_audit_script 1800 essential_fetch.py
    run_audit_script 900 experiment.py auxiliary
    run_audit_script 900 experiment.py controls
    run_audit_script 600 preflight.py
    run_audit_script 600 panel.py C
    run_audit_script 60 freeze.py C
    ;;
  predict-C)
    run_audit_script 1200 inference.py C full 8
    ;;
  review)
    run_audit_script 900 experiment.py outcomes
    run_audit_script 600 score.py C
    run_audit_script 600 statistics_audit.py C
    run_audit_script 600 preflight.py final
    run_audit_script 900 finish_checks.py
    run_audit_script 300 barcodes.py
    run_audit_script 300 compact.py --extract
    run_audit_script 300 figures.py
    run_audit_script 600 notebooks.py
    ;;
  *) echo "Expected prepare, predict-A, prepare-C, predict-C or review";exit 2;;
esac
