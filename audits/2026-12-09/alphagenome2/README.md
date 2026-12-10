# AlphaGenome 2 retrospective audit

The replicated finding concerns the choice of a reference cell type when assessing ordinary gene expression in human bone marrow. The natural-variant test concerns directional transfer to intestinal tissue and has exploratory status. Read the results and their scope in the [report](REPORT.md) and [finish review](finish_review.md).

## Inspect the results

| Item | Contents |
|---|---|
| [Expression notebook](notebooks/01_expression.ipynb) | Executed analysis, four-band curves, paired uncertainty, controls and figure |
| [Variant notebook](notebooks/02_variants.ipynb) | Executed panel check, sign accuracy, uncertainty and figure |
| [Expression plot](figures/expression_accuracy.svg) · [PNG](figures/expression_accuracy.png) | Development and independent replication |
| [Variant plot](figures/variant_direction.svg) · [PNG](figures/variant_direction.png) | Full eligible release intersection and benchmark subset |
| [Specifications](specs/design.md) · [Reservation](specs/reservation.json) · [Replication plan](specs/replication_plan.md) | Frozen rules, study identity and outcome-release record |
| [Model and source bindings](evidence/provenance.json) · [Input inventory](evidence/input_manifest.json) | Versions, upstream URLs, rights, byte sizes, SHA-256 and retrieval roles |
| [Split and panel audit](evidence/split_audit.json) · [Independent recheck](evidence/source_recheck.json) | Label-free level assignments, gene-key coverage, source membership, intervals and study overlap |
| [Ledger](evidence/axis_ledger.tsv) · [Exposure history](evidence/exposure.jsonl) | Accepted and unsuccessful tests, coverage and stopping decisions |
| [Numerical results](results) · [Scripts](scripts) | Plot tables, per-comparison scores, genomic-block deletions, anonymized variant accuracy credits and generating code |

## Reproduce

Run from this directory with Python 3.13.2. The pinned packages are the versions used for this audit. The compact check requires only the files in this bundle. It reconstructs expression contrasts and intervals from paired comparisons and cluster deletions, reconstructs directional accuracy from per-example credits and redraws both figures.

```sh
shasum -a 256 -c SHA256SUMS
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/reproduce.py compact
```

The full reconstruction fetches the published inputs, resolves row identities, verifies checkpoint splits and recomputes every score from the archived AG2 predictions and experimental measurements. Allow about 4 GB for inputs plus working space. The large inputs are the 3.05 GB normal/CHIP marrow H5AD and the 333 MB annotation. Only normal primary cells enter scoring. Indexed range requests read about 25 MB of GTEx nominal summary statistics. Choose a private cache on local disk and retain it for repeat runs.

```sh
export SPECTRA_CACHE="$PWD/../ag2-inputs"
python scripts/reproduce.py full
python scripts/execute_notebooks.py
```

The notebooks also run directly with a Python kernel from this environment. They recompute the displayed results from the compact evidence. When the source cache is present they perform an additional source-level calculation. Public dates, fingerprints and the original exposure record describe the first execution. Later replays use the same frozen choices.

## Reading the evidence

Expression values in the curves are mean across-gene Spearman correlations. Source choices and targets have explicit weights in the design. One point estimate can represent many genes, cell types and donors, so its independent sample size is given in genomic blocks and, for replication, in donors. Row-key restoration uses the upstream cell-blind reference only for identity matching. The GTEx v8 whole-blood median is the expression baseline.

The variant panel is a fixed previously scored GWAS cohort. A row of `variant_pair_scores.tsv.gz` records one exact allele–gene comparison with an opaque identifier, genomic block, distance band and accuracy credit. Unmatched keys and exclusions appear in the candidate manifest. The SVG and PNG plots use the tab-separated curve data in `results/`. No inference service or paid compute is needed to reproduce the audit.

## Sources and redistribution

The numerical audit, figures and scripts form the shareable package. Retrieve model outputs and third-party source measurements from the public locations in the input inventory under their original terms. The BMMC score producer licenses its code as MIT and specifies that derived tables retain underlying data terms. AG2 terms govern model outputs. The package contains study-level statistics and deidentified comparison records. [AG2 terms](https://deepmind.google.com/science/alphagenome/terms) · [BMMC benchmark release](https://github.com/originalhandsanitizer/context-aware-s2f-benchmark/tree/12b4ebb09584fb68f21821a8078b590fba14ce5b) · [GTEx open data](https://gtexportal.org/home/documentationPage) · [CELLxGENE collection](https://cellxgene.cziscience.com/collections/2317da21-e990-4002-85e2-b75f94f78403)

The [download inventory](evidence/downloads.tsv) gives the sizes, row counts and digests of the shareable analysis files. The [checksum manifest](SHA256SUMS) covers that inventory and the rest of the package. The controller manages public hosting and submission.
