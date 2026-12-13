# AlphaGenome 2 · human expression and natural variants

Start with the [report](REPORT.md), [decision ledger](LEDGER.md) and [finish review](finish_review.md). The [methods](PROVENANCE.md) and [input manifest](provenance/inputs.json) describe source restrictions, model identities and retrieval. This is a retrospective analysis of archived API results. The expression result concerns proxy labels for held-out genes. The variant analysis is exploratory.

## Run with the compact evidence

From the directory containing this file, use Python 3.12. The package versions in requirements.txt were used on Linux. The second and third commands below check and redraw the numerical evidence. The fourth recreates and executes both notebooks.

```sh
python -m pip install -r requirements.txt
python src/validate.py
python src/figures.py
python src/notebooks.py
```

There is no need to download model weights, configure an API key or use a GPU. The executed notebooks contain inline PNG figures and tables. [Expression](notebooks/01_expression.ipynb) recomputes donor-level differences, coverage, sensitivities and genomic distance summaries. [Variants](notebooks/02_variants.ipynb) replays clustered sign estimates and overlap. Re-running notebooks or plots can change file hashes. Verify the delivered copy first.

## Rebuild from primary files

Check the original data and model output terms before use. Use an isolated environment and a new output directory. Only the cache is reusable across runs.

```sh
python src/replay.py ../recomputed ../data-cache
```

This downloads and checks pinned files, reconstructs the split and score alignment, recomputes panels, estimates, diagnostics and checks, regenerates figures and notebooks, and compares all 26 result tables and metric files. Allow about 20 GB of working space on a filesystem supporting sparse files. The Scooby ZIP has a logical length near 50 GB. Only its index and selected records are transferred. The two large matrices total 5.9 GB. Interrupted range retrieval resumes from cache. Use a separate new output path after interruption. A changed upstream checksum calls for an explicit provenance review. Do not reset the original inputs manifest. The bundled replay used cached source bytes and newly computed intermediates. It also runs [a separate finish check](src/review.py) against the original matrices and verifies all 588 source ranges against the archived checksums. See the [results](provenance/review_checks.json) and [label crosswalk with coverage](provenance/mapped_labels.csv).

## Evidence guide

| Location | Contents |
|---|---|
| spec/ | Search scope, original rules, label mapping, replication and additional checks |
| provenance/ | Input URLs and hashes, split validator output, cache row keys, source and baseline joins, levels, support, exposure receipts, range checks |
| results/A and B prefixes | Development and replication tables for expression. The compressed scores are one record per donor, target and alternative. Matched scores use a separate file. |
| results/609 and 021 prefixes | OneK1K and BLUEPRINT, respectively. Each scored row is one available variant–gene sign comparison. The positional key rid is the zero-based control-row index across the two source files. |
| figures/ | SVG and PNG renderings. Each plot reads the corresponding curve, distance, extra curve and metric files. |
| src/ | Retrieval, alignment, membership, scoring, validation, notebook and figure scripts |
| inventory.json | Byte sizes, SHA-256 hashes and table counts for the release, excluding the inventory itself |

In the expression tables, d is an anonymous donor index within cohort, k identifies a donor–target, ti and si are indexes into conditions.csv, sim is prospective profile correlation, and level runs from closest to farthest. The five-level r series is primary. The raw series is uncentered across types. The length, zero and agnostic series are fixed controls. Fine and rank rows report denser diagnostics. Intervals labeled lo and hi are 95%. Genomic distance and variant plots use block or cluster resampling instead of donor intervals. In the variant tables, correct is sign agreement and positive is the always-positive baseline. No sequence, variant name or intervention ranking is distributed.

A separate controller handles review, hosting and submission. This directory supplies durable local evidence without a public submission or private receipt.
