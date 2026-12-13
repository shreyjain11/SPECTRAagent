#!/usr/bin/env bash
# Reproduce only the already public historical benchmark arms. Run in a separate copy.
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=3 USE_HUB_KERNELS=NO
: "${ANALYSIS_PY:=python}"
: "${INFERENCE_PY:=python}"
: "${MODEL_DIR:?Set MODEL_DIR to an absolute path for a clean model snapshot}"
export MODEL_DIR
case "${1:-}" in
  assets)
    "$INFERENCE_PY" - <<'PY'
import os
from huggingface_hub import snapshot_download
snapshot_download('google/cellgemma-e4b',revision='6212145e0131d3744171739ea5232afc6aaa7c76',
                  allow_patterns=['model*','config.json','generation_config.json','tokenizer*','kg_sentences.json'],
                  local_dir=os.environ['MODEL_DIR'])
PY
    "$ANALYSIS_PY" src/sources.py
    "$ANALYSIS_PY" src/provenance.py release
    ;;
  A|B)
    k=$1
    if [ "$k" = A ]; then "$ANALYSIS_PY" src/acquire.py H 4; fi
    "$ANALYSIS_PY" src/acquire.py "$k" 4
    "$ANALYSIS_PY" src/membership.py "$k"
    if [ "$k" = B ]; then "$ANALYSIS_PY" src/provenance.py overlap; fi
    "$ANALYSIS_PY" src/reduce.py "$k" reference
    "$ANALYSIS_PY" src/gate.py "$k"
    export HF_HUB_OFFLINE=1
    for stage in pilot full long; do "$INFERENCE_PY" src/generate.py "$k" "$stage"; done
    "$INFERENCE_PY" src/parity.py "$k"
    "$ANALYSIS_PY" src/reduce.py "$k" truth
    "$ANALYSIS_PY" src/score.py "$k"
    "$ANALYSIS_PY" src/robust.py "$k"
    ;;
  review)
    "$ANALYSIS_PY" src/provenance.py closure
    "$ANALYSIS_PY" src/decoded.py export
    "$ANALYSIS_PY" src/agreement.py
    "$ANALYSIS_PY" src/receipt.py
    "$ANALYSIS_PY" src/batches.py A
    "$ANALYSIS_PY" src/batches.py B
    "$ANALYSIS_PY" src/plots.py
    "$ANALYSIS_PY" src/notebooks.py
    ;;
  *) echo "Use assets, A, B or review"; exit 1 ;;
esac
