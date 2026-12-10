# PIE expression-response transfer audit

The [report](REPORT.md) and [axis ledger](axis_ledger.md) give the results, uncertainty and limits. The executed notebooks show the [source and panel checks](notebooks/01_source_and_panel_audit.ipynb) and [accuracy calculations](notebooks/02_accuracy.ipynb). Website plots are in [figures](figures/). The [finish review](finish_review.md) records the actual stop decision. The [compact metrics](results/summary.json) index the selected tests and population coverage.

**Model attribution.** Verma R, Adduri A, Bevilacqua B, Eraslan B, Burke DP, Goodarzi H, Roohani Y. *PIE: Generalizing perturbation effects across unseen perturbations, contexts and datasets* (2026). New calculations in this archive use the released, unmodified K562-held-out model. [Preprint](https://doi.org/10.64898/2026.10.02.756297) · [Model release](https://huggingface.co/arcinstitute/PIE_replogle_wdataset/tree/055c7a2cabdaff5659121c64fa2b609c231fc5be/k562)

## Inspect or redraw

Run commands from the directory containing this README. A Python environment with NumPy, pandas, SciPy, Matplotlib, nbformat, IPython and PyArrow can inspect the saved evidence. The analysis uses scikit-learn and PyYAML. The package contains the machine-readable tables, pre-outcome rules, figures, executed notebooks and scientific code. Unsorted profile and cluster identifiers are stable pseudonyms.

```sh
python scripts/validate_package.py
python scripts/figures.py
python scripts/notebooks.py sources
python scripts/notebooks.py accuracy
```

The first command checks the original frozen records, every published table checksum, notebook outputs, figures and internal links. The second regenerates the SVG and PNG files from the saved numbers. The notebooks also run interactively in Jupyter. The script executes each cell in an IPython interpreter and captures its real table and image outputs. Its in-process execution works without binding a local kernel port.

## Recompute from public inputs

Run the full replay inside a copy of the package and preserve the original archive. The commands below use a separate cache for the large inputs. Allow about 25 GB of working storage for selective source vectors, the model, measurements and prediction caches, with additional storage for the Python environment. No training, paid API or generation of new embeddings is required. Use an accelerated PyTorch installation supported by the execution device. Point `PIE_CODE` at a checkout of this exact revision.

```sh
git clone https://github.com/ArcInstitute/pie.git pie-upstream
git -C pie-upstream checkout --detach e6eae9f78a05961edd6e090183e3bccb15950e8c
export PIE_CODE="$PWD/pie-upstream"
export PIE_AUDIT_CACHE="$PWD/.audit-cache"
python -m venv .audit-env
. .audit-env/bin/activate
python -m pip install "$PIE_CODE" scikit-learn requests matplotlib nbformat ipython ipykernel
export MPLCONFIGDIR="$PIE_AUDIT_CACHE/matplotlib"
export PYTHONPATH="$PIE_CODE/src"
python scripts/fetch.py metadata
python scripts/fetch.py training
python scripts/fetch.py inference
python scripts/panel.py
python scripts/qualify.py
python scripts/verify_features.py
python scripts/label_equivalence.py
python scripts/shared_scale.py
python scripts/verify_split.py
python scripts/text_subset.py A
python scripts/text_subset.py B
python scripts/fetch.py A_score
python scripts/k562_counts.py
python scripts/baseline.py A
python scripts/inference.py calibration --device cuda
python scripts/score.py calibration
python scripts/input_coverage.py
python scripts/runtime_donors.py > evidence/accelerator_donors.json
python scripts/code_identity.py > evidence/source_identity_gpu.json
python scripts/inference.py A --device cuda
python scripts/score.py A
python scripts/analyze.py A
python scripts/diagnostics.py A
```

Replication was reserved during the original run. The original decision and hashes are in [release_B.json](evidence/release_B.json). For a fresh replay, copy the package into a new working directory and move the original receipt outside that copy before running the release command. Regenerated numerical hashes can vary across accelerator and library builds. Compare the fresh A gates and decision before accessing the replication measurements.

```sh
python scripts/freeze_replication.py
python scripts/release.py
python scripts/ranged_fetch.py B_score
python scripts/cell_counts.py
python scripts/baseline.py B
python scripts/inference.py B --device cuda
python scripts/score.py B
python scripts/analyze.py B
python scripts/diagnostics.py B
python scripts/training_overlap.py
python scripts/native_de.py
python scripts/de_diagnostic.py
python scripts/shared_scale.py --score
python scripts/verify_split.py
python scripts/ledger.py
python scripts/summary_metrics.py
python scripts/finish_checks.py
python scripts/figures.py
python scripts/provenance.py
python scripts/notebooks.py sources
python scripts/notebooks.py accuracy
```

Pass `--device cpu` for CPU inference. On a limited device process consecutive disjoint slices with `--start` and `--stop`. The scoring script requires exactly one prediction per frozen profile. Use a new prediction cache when changing the processing slices. The stored input receipts, code pins, model identity, environment and local cache layout are described in [provenance](evidence/provenance.json). Native K562 per-profile scores from the authors stay in the retrieval cache. Their new grouped summaries and the 16-profile calibration are included. The paper's reported quantities and their metric definition are documented in [prior work](evidence/prior_work.md).

## Files and reuse

- `specs/` contains the frozen design, the prospective panel repair, checksums and diagnostic rules.
- `evidence/` contains checkpoint and split proofs, anonymous row-to-source maps, original and repaired panel gates, token-range verification, calibration, exposure and replication records.
- `results/profiles_*.csv.gz` holds one row per evaluated experimental profile, including measured cell count, tested readouts, actual rank accuracy, the fixed transfer score and DE metrics. `coordinate_check_*.csv.gz` gives four hash-selected coordinates per profile, including actual predictions, the measured LFC rank, DE call and a verification digest of the source measurement. Raw third-party expression matrices are retrieved from the pinned releases. Stable pseudonyms support validation without a named target ranking.
- `results/curves_*.csv` contains point estimates, confidence intervals, actual similarity, level counts and both five- and ten-level curves. `tests_*.json` contains the entire frozen conjunction. `figure_*.csv` and `de_endpoint_diagnostic.csv` contain the numerical values used in the website figures.
- Third-party data, model weights, large source embeddings and unrestricted query tables are retrieved from the original providers. Raw runtime logs are local. Exact full gene-wise predictions are reproducible from the checkpoint, public measurement references and frozen queries.

Arc’s license limits use of the model to non-commercial purposes and requires a prominent paper citation when sharing outputs. The full model citation appears above. Replogle et al.'s original Figshare release lists CC BY 4.0. The prepared Orion release lists CC BY-NC-SA 4.0. Upstream code is CC BY-NC-SA 4.0. Other source assets retain the terms of their providers. This package supplies download instructions for those assets. [Model terms](https://huggingface.co/arcinstitute/PIE_replogle_wdataset/blob/055c7a2cabdaff5659121c64fa2b609c231fc5be/MODEL_LICENSE.md) · [Acceptable use](https://huggingface.co/arcinstitute/PIE_replogle_wdataset/blob/055c7a2cabdaff5659121c64fa2b609c231fc5be/MODEL_ACCEPTABLE_USE_POLICY.md) · [Replogle data](https://doi.org/10.25452/figshare.plus.20029387.v1) · [Orion data](https://huggingface.co/datasets/arcinstitute/PIE_x_atlas_orion)
