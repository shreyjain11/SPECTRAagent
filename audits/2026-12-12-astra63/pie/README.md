# PIE generalizability audit

**Model attribution**  
Verma, R. et al. (2026). [PIE: Generalizing perturbation effects across unseen perturbations, contexts and datasets](https://doi.org/10.64898/2026.10.02.756297). Arc Institute. This independent, non-commercial analysis uses fresh outputs of their original K562-held-out model. Arc has not reviewed or endorsed it.

Start with [REPORT.md](REPORT.md) and [the main figure](figures/accuracy.png). The [development notebook](notebooks/01_development.ipynb) and [replication notebook](notebooks/02_replication.ipynb) have saved outputs. The analysis concerns aggregate expression accuracy in public human cell-line measurements. Opaque unit codes support joins and resampling. No intervention rankings are provided.

## What is included

| Location | Use |
|---|---|
| `spec/` | Initial reasoning, quantitative contract, unsuccessful preflight and independent replication plan |
| `evidence/frozen_*.json`, `evidence/repair_plan.json` | Timestamped hashes of the plans, panels and relevant code |
| `evidence/split_audit_*.json`, `join_*.json`, `source_index.csv`, `lookup_*.json` | Checkpoint, all source rows, membership checks and token indices in scored row order |
| `evidence/files_*.json`, `code.json`, `ranges.json`, `lineage.json` | Source and data verification, including pinned token slices |
| `evidence/panel_*.json`, `results/prospective*.csv` | Prospective sample frame, similarity, ties and cutpoints including the unsuccessful panel |
| `results/scores_*.csv`, `results/curves_*.csv`, `evidence/decision_*.json` | New example-level scores, figure data, intervals and decision checks |
| [Ledger](LEDGER.md), [finish review](finish_review.md), [provenance](provenance.json) | Decisions and attempts, final review, retrieval details |
| [Independent reconstruction](evidence/finish_checks.json) | Cross-screen cell matches, rederived features, primary scores and fixed baseline |
| `scripts/`, `figures/`, `notebooks/` | Analysis, static PNG and SVG plots and executed notebooks |
| `MANIFEST.csv` | File sizes, SHA-256 and data row counts. Relative paths are ready for the controller to host |

Letters encode execution history. A is day 6, B is the **unscored** Orion feasibility screen, C is the independent day-8 screen. B has no outcome file. The controller handles review, Git, hosting and SPECTRA submission. No external upload is implied.

## Reproduce the small analysis

Use Python 3.12 from this directory, with a fresh environment. No model or large inputs are needed. The notebook builder runs both notebooks on a local kernel. The optional online check retrieves just the official symbol vocabulary, row-key arrays and split files into the sibling cache when absent.

```bash
python -m pip install -r requirements-review.txt
python scripts/compact.py
python scripts/compact.py --online
python scripts/statistics_audit.py A
python scripts/statistics_audit.py C
python scripts/figures.py
python scripts/notebooks.py
```

Work on a copy when regenerating files. Archive hashes refer to the supplied versions. To inspect the executed notebooks without rerunning them use a notebook viewer. The figures can be redrawn from the curve CSVs with only matplotlib, pandas and NumPy. The score files contain all quantities needed for the headline intervals. No single-cell matrix or GPU is needed for those calculations.

For a numerical cross-check run `python scripts/release.py --check`. The optional `python scripts/review_replay.py` tests exact regeneration of the tables, decision files, plot files and notebook outputs in a temporary copy. Differences in software, fonts and hardware may affect exact equality. The [saved replay](evidence/replay.json) used the recorded environment.

## Reproduce from primary inputs

Read [METHODS.md](METHODS.md) for the exact estimand, access rules, schema and quality checks. Download the PIE source from the [pinned GitHub tree](https://github.com/ArcInstitute/pie/tree/e6eae9f78a05961edd6e090183e3bccb15950e8c) and the three specified files from the [model revision](https://huggingface.co/arcinstitute/PIE_replogle_wdataset/tree/055c7a2cabdaff5659121c64fa2b609c231fc5be/k562) under the model terms below. Prepare a separate empty replay folder with copies of only `spec/` and `scripts/` before running the stages. The script refuses a scored package for its first stage. This protects the historical seals.

```bash
export PIE_ASSETS="$PWD/../assets" PIE_WORK="$PWD/../cache"
mkdir -p "$PIE_ASSETS" "$PIE_WORK"
git clone https://github.com/ArcInstitute/pie.git "$PIE_ASSETS/upstream"
git -C "$PIE_ASSETS/upstream" checkout e6eae9f78a05961edd6e090183e3bccb15950e8c
for file in best_auprc.ckpt config.yaml data_stats.json
do
  curl --fail --location "https://huggingface.co/arcinstitute/PIE_replogle_wdataset/resolve/055c7a2cabdaff5659121c64fa2b609c231fc5be/k562/$file" -o "$PIE_ASSETS/$file"
done
# Use a CUDA-capable environment with the pinned source dependencies.
# See environment.json for the versions used here. Install nbclient if needed.
bash scripts/replay.sh prepare
bash scripts/replay.sh predict-A
bash scripts/replay.sh prepare-C
bash scripts/replay.sh predict-C
bash scripts/replay.sh review
```

The two prediction stages require a suitable CUDA GPU. The review stage includes an independent reconstruction from the source files with `scripts/finish_checks.py`. Use Linux with GNU timeout. Reserve approximately 45 GB of scratch for a fresh run plus the environment. The NCBI embedding cache uses a sparse file whose apparent size is 43.18 GB. Only verified query ranges are populated. Use a sparse-capable filesystem or allow another 44 GB. The loader refuses a missing query range. Source downloads are resumable. For constrained connections set `GWPS_STREAMS` to a small positive integer. Temporary transfer failures may require waiting for a service limit to reset. Do not submit a replay as another independent sample.

## Data and permissions

* [PIE model license](https://huggingface.co/arcinstitute/PIE_replogle_wdataset/blob/055c7a2cabdaff5659121c64fa2b609c231fc5be/MODEL_LICENSE.md) and [acceptable use](https://huggingface.co/arcinstitute/PIE_replogle_wdataset/blob/055c7a2cabdaff5659121c64fa2b609c231fc5be/MODEL_ACCEPTABLE_USE_POLICY.md) apply to the model. The upstream code has its own [CC BY-NC-SA 4.0 terms](https://github.com/ArcInstitute/pie/blob/e6eae9f78a05961edd6e090183e3bccb15950e8c/LICENSE.md).
* [Replogle et al.](https://doi.org/10.1016/j.cell.2022.05.013) and [Nadig et al. data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE264667) underlie [Arc's prepared release](https://huggingface.co/datasets/arcinstitute/PIE_replogle_nadig_essential). Download it and [PIE sources](https://huggingface.co/datasets/arcinstitute/PIE_sources) under the applicable source terms. The pinned dataset cards do not specify a blanket license for all inputs.
* [Peidli et al., scPerturb](https://doi.org/10.5281/zenodo.7041849) released the harmonized count files under CC BY 4.0. We computed new group means and scores. [The original deposit](https://doi.org/10.25452/figshare.plus.20029387.v1) distinguishes the two experiments.
* [Huang et al., X-Atlas/Orion](https://doi.org/10.1101/2025.06.11.659105) and [the Arc derivative](https://huggingface.co/datasets/arcinstitute/PIE_x_atlas_orion) supplied metadata and unperturbed means for feasibility only. The derivative is CC BY-NC-SA 4.0. Retain attribution and that license for adaptations of this material.
* We include audit calculations and instructions. Third-party weights, embeddings, expression matrices, full prediction arrays and runtime logs are excluded. Recreate them in private scratch with the scripts above.
