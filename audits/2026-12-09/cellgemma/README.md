# CellGemma retrospective expression-shift audit

[Report](REPORT.md) · [Source and panel notebook](notebooks/01_source_and_panels.ipynb) · [Accuracy notebook](notebooks/02_accuracy.ipynb) · [Machine-readable decision](results/audit-result.json) · [Axis ledger](results/axis-ledger.tsv) · [Finish review](finish_review.md)

This package evaluates Google DeepMind's released CellGemma E4B on historical single-gene measurements in Replogle K562 and Arc H1 cells. The public artifacts use condition codes and aggregate readout accuracy. The fitted checkpoint, historical expression matrices and raw runtime transcripts are retrieved or retained separately.

## Reproduce the delivered figures

Source preparation began on Python 3.13. Numerical scoring, figure generation and the delivered notebooks ran on ARM64 Linux with Python 3.12.3. From this directory, create an isolated environment and install the recorded versions. The standard-library download and reconstruction instructions are below.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements-analysis.txt
python scripts/verify_package.py
python scripts/figures.py
```

The figures are in `figures/`. They read the numerical curve files in `data/`, decision files in `results/` and prospective level summaries in `provenance/`. A fresh extraction regenerated all six SVG/PNG pairs byte for byte. Both notebooks include executed cell outputs and embedded figures. [Clean-copy verification](provenance/redistribution-check.json) Open them from a Python Jupyter kernel with the analysis requirements installed. The commands `python scripts/notebooks.py panels` and `python scripts/notebooks.py accuracy` rebuild and execute them.

## Recompute measurements and accuracy

Allow about 30 GB for the public expression inputs, and another 16 GB if retrieving the original model. Install Poppler's `pdftotext` for the executable literature-binding check. Set the cache locations to directories on your own machine. These directories hold third-party inputs and intermediate matrices.

```sh
export AUDIT_SOURCE="$PWD/.cache/source"
export AUDIT_WORK="$PWD/.cache/work"
python scripts/retrieve.py --source "$AUDIT_SOURCE"
for s in A B; do
    python scripts/sources.py "$s" reference
    python scripts/sources.py "$s" inputs
done
for s in A B; do
    python scripts/sources.py "$s" panel
    python scripts/amplitude.py "$s" panel
    python scripts/amplitude.py "$s" placebo
    python scripts/dispersion.py "$s" panel
done
python scripts/validate_split.py
python scripts/check_collections.py
python scripts/check_features.py
for s in A B; do
    python scripts/sources.py "$s" outcomes
    python scripts/source_replay.py "$s"
    python scripts/verify_outputs.py "$s"
    python scripts/score.py "$s"
    python scripts/amplitude.py "$s" score
    python scripts/dispersion.py "$s" score
    python scripts/diagnostics.py "$s"
done
python scripts/summarize.py both
python scripts/review_evidence.py
python scripts/ledger.py
python scripts/figures.py
```

This replay uses the delivered sparse decoded corrections. Their rows follow the prospectively hashed condition order. Their columns follow the unique eligible readouts in native evaluation-file order, retained by `sources.py`. The calibration-mean prediction plus each sparse correction recovers the numerical model shift. Full source-group joins and uncertainty calculations are executable. The original run opened discovery outcomes first, then opened confirmation under `frozen/confirmation.json`.

## Repeat model inference

Use the same model revision and the inference software recorded in `provenance/runtime.json`. The model runner accepts only the two frozen benchmark panels. The published full weights can be used directly. The optional lookup cache reads verified original checkpoint values for every consumed row of the large per-layer embedding table. The 4,410 block digests in `provenance/embedding-blocks.json.gz` derive from the complete checksum-verified shard. The optional comparison script logic is implemented by `scripts/lookup_cache.py` and the forward hook in `scripts/model.py`.

```sh
python scripts/retrieve.py --source "$AUDIT_SOURCE" --weights "$PWD/.cache/weights"
python scripts/check_checkpoint.py --weights "$PWD/.cache/weights" --tree "$AUDIT_SOURCE/model-tree.json" --output "$AUDIT_WORK/checkpoint-replay.json"
# Install the recorded GPU stack in a separate environment.
python -m pip install -r requirements-inference.txt
# After the panels above are built, reproduce the already released confirmation opening.
cp frozen/confirmation.json "$AUDIT_WORK/B-open.json"
```

The exact batch boundaries and generation settings are recorded in `provenance/runtime.json`. For the 256- and 1,024-token runs, use `scripts/model.py` once per listed successful batch with the study letter, `--device cuda`, `--source "$AUDIT_SOURCE"`, `--work "$AUDIT_WORK"`, `--weights "$PWD/.cache/weights"`, `--tokens`, `--offset`, `--limit` (exclusive end index) and `--batch`. Preserve the 20261209 seed at each batch start. Sampling can vary with hardware and software. Once the raw generations are present, `scripts/decode.py A` and `scripts/decode.py B` recreate the compact numerical predictions. Use `--budget 1024` for the separate length checks, then run `scripts/verify_outputs.py A --runtime` and its B counterpart. With the inference environment active, repeat `scripts/check_decoder.py A` and `scripts/check_tokens.py A --weights "$PWD/.cache/weights"` for both studies. These commands run the publisher's numerical decoder and re-decode every response from its token IDs. Raw gene lists and machine-specific logs are private runtime files.

The additional K562 development check uses the publisher's example cap of 8,192. Run the two offsets separately in the inference environment, then score them in the analysis environment.

```sh
for offset in 0 8; do
    python scripts/publisher_length.py generate --offset "$offset" --weights "$PWD/.cache/weights" --work "$AUDIT_WORK" --source "$AUDIT_SOURCE"
done
python scripts/publisher_length.py score
```

The two inference checks above accept `--publisher-only` for these 12 K562 responses. The original H1 confirmation uses the plan in [the frozen notice](frozen/confirmation.json).

## Files and provenance

- `frozen/` contains the original plan, amendments, confirmation release and chronological hash receipts.
- `data/` contains prospective assignments, readout-level aggregate curves, unordered condition scores and sparse numerical model corrections. Condition scores have equal weight within each reported mean.
- `results/` contains the frozen decisions, control results, bootstrap intervals and hypothesis ledger.
- `provenance/` records original source URLs, revisions, checksums, sample lineages, checkpoint bindings, actual source-group joins, compute probes and inference receipts.
- `downloads.tsv` gives relative artifact names, byte sizes, record counts where applicable and SHA-256 checksums. Hosted URLs are assigned by the submission controller.

The Arc Virtual Cell Atlas identifies its 2025 challenge data as CC0. Replogle et al. supply the original K562 archive under CC BY 4.0. Google released the checkpoint and public inference example under Apache 2.0. See [attribution](NOTICE.md) and the normalized [source manifest](provenance/provenance.json).
