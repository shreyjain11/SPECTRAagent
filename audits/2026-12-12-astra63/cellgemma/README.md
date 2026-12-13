# CellGemma · retrospective expression benchmark

Start with [the report](REPORT.md), [the evidence notebook](01-evidence.ipynb) and [the accuracy notebook](02-accuracy.ipynb). Both notebooks contain executed results and embedded figures. The [ledger](ledger.csv) separates conclusions from alternatives. [finish_review.md](finish_review.md) records the final review. This package contains no raw single-cell matrices, model weights, condition rankings, generated gene lists or access credentials.

## Read or reproduce the compact results

Use Python 3.12 in the unpacked `audit` directory. No GPU or model download is needed for this path. Run the integrity check first. The review script checks the original frozen receipts before any full rerun. Re-executing notebooks changes their embedded outputs and therefore their hashes. Keep the original archive.

```bash
python3 -m venv .review
.review/bin/python -m pip install -r analysis-requirements.txt
.review/bin/python src/recheck.py
.review/bin/python src/decoded.py
.review/bin/python src/review.py
.review/bin/python src/plots.py
.review/bin/python src/notebooks.py
```

* `design/` holds the original contracts, timestamps and hashes, readout tables and gate decisions. `C` measures cosine similarity to a constant signed historical response. Group 1 is closest. Levels are assigned by tied midranks within each context.
* `evidence/` records file and checkpoint identity, split evidence, input digests, per-condition generation and decoder replay. Each source row links an exact ordered set of cell IDs and row offsets. Recreate these joins against the public objects with `src/membership.py`. An opaque condition or readout key is the first 16 hex digits of SHA-256 of its uppercase source symbol. The source table prefixes identify history, first or second test half and control pools 0–4. No cell identifiers are packaged.
* `results/*_scores.csv.gz` holds one row per condition, method, grid and level. `BA` means balanced direction accuracy, `up` and `down` are signed recalls. Blank cells mean inapplicable or undefined, including correlation with a constant predictor. `*_overall.csv` contains all-feature scores. `*_checks.csv` contains paired diagnostic contributions. `*_curve.csv`, `*_stats.json` and `*_figure.csv` provide plot data and decisions. Proportions are stored on a 0–1 scale. Differences are signed.
* `results/*_direction.npz` contains derived signs only. Arrays follow feature file order, including the full matched feature universe. The two-dimensional median-adjusted truth array uses eligible columns only. Rows follow case order except for the two independent half arrays with a leading axis of length two and the separate placebo matrix. The historical mean and prior are vectors. Long generation uses the first 12 rows. Recheck recalculates every direction curve, its intervals and selected controls. Continuous correlation and absolute errors are saved as condition scores. Rebuilding those from expression vectors requires the full path below.
* `results/*_decoded.npz` stores the exact float32 model shifts with features on rows and anonymous conditions on columns. The main matrix is named `model`, the first-12 sensitivity matrix `long`. Verify column digests and signs with `src/decoded.py`. No raw cell expression profiles appear here.
* `figures/` provides PNG and SVG. `checksums.json` provides bytes and SHA-256 for each payload and row counts for CSVs. Large intermediates and runtime logs are excluded.

## Reproduce the full measured analysis

Use a separate extraction and clean work directory. The original locks are retained as the record of this study. A rerun is a reproduction on already seen data. Full reproduction needs Internet access, curl, Poppler pdftotext, a BF16-capable GPU with memory for the original model, two Python environments and roughly 65 GB free for archives, weights and scratch before environment installation. Reserve the GPU appropriately on shared machines. Native sampling can change across kernels, devices and library builds even at the same seed.

```bash
python3 -m venv .cpu
python3 -m venv .model
.cpu/bin/python -m pip install -r analysis-requirements.txt
.model/bin/python -m pip install --index-url https://download.pytorch.org/whl/cu130 torch==2.10.0
.model/bin/python -m pip install -r inference-requirements.txt
export ANALYSIS_PY="$PWD/.cpu/bin/python"
export INFERENCE_PY="$PWD/.model/bin/python"
export MODEL_DIR="$PWD/../model"
export AUDIT_WORK="$PWD/../work"
bash src/reproduce.sh assets
bash src/reproduce.sh A
bash src/reproduce.sh B
bash src/reproduce.sh review
```

The release was already staged locally for this run. The helper retrieves the same revision on a fresh machine. The archived implementation at each lock is the matching file under `src/` or, for changed files, the SHA-matched `design/{panel}-{filename}.txt` snapshot. A metadata arithmetic correction and display and packaging changes affected previously locked scripts. See run-notes.txt in design. The original experiment used the native release with BF16 weights, no quantization, and the matched numerical decoders. The package rechecks provider checksums for archived objects, Git blobs and LFS hashes for model assets, and strictly checks the reviewed report and model card before using them. If an upstream document changes, recover the version matching the receipt. Use a fresh working directory if a transfer is interrupted during the last range. Evidence files with run timestamps or hardware-dependent samples need not have identical bytes across reruns.

## Sources and use

* Google DeepMind, [CellGemma](https://deepmind.google/models/gemma/cellgemma/), [technical report](https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf) and [pinned release](https://huggingface.co/google/cellgemma-e4b/tree/6212145e0131d3744171739ea5232afc6aaa7c76). The local prompt, batched generation and reconstruction code adapts the Google card under [Apache 2.0](https://www.apache.org/licenses/LICENSE-2.0). See NOTICE.md.
* Arc Institute, [Virtual Cell Atlas](https://arcinstitute.org/tools/virtualcellatlas) and [2025 H1 study](https://arcinstitute.org/news/behind-the-data-virtual-cell-challenge), public CC0 1.0. Use the original 2025 training and test objects and split CSVs. The validation name list is an exclusion.
* Replogle et al., [Cell 2022](https://doi.org/10.1016/j.cell.2022.05.013), [original deposit](https://doi.org/10.25452/figshare.plus.20029387.v1), harmonized by Peidli et al. in [scPerturb](https://doi.org/10.5281/zenodo.13350497), CC BY 4.0. The file is `ReplogleWeissman2022_K562_gwps.h5ad`. Derived aggregate accuracies, signed differences and condition summaries are transformations by this audit. [CC BY 4.0 terms](https://creativecommons.org/licenses/by/4.0/).
* [SPECTRA protocol](https://spectra.yashaektefaie.com/protocol.md) and [finish review](https://spectra.yashaektefaie.com/finish.md). No hosting or submission is performed by these scripts.
