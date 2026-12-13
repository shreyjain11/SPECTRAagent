# Where CellGemma predicts expression direction more accurately

**Replicated for a bounded retrospective question.** In two human cell screens, CellGemma more often predicted the direction of expression change for genes whose past shifts in that cell line were consistent. The same gradient appeared with a simple historical mean. Substituting another condition’s forecast barely changed the gap. The results support a way to anticipate **which readouts are easier**. They give little evidence that this gradient reflects condition-specific prediction.

## New measurements

We ran [google/cellgemma-e4b](https://huggingface.co/google/cellgemma-e4b/tree/6212145e0131d3744171739ea5232afc6aaa7c76) in BF16 with its matching numerical decoders. Each condition received one forecast. Balanced accuracy averages the fractions correct on measured increases and decreases, giving each direction equal weight. Chance is 50%. The gap compares the most and least historically consistent fifths of readouts within each condition.

| Study and role | Conditions | Readouts per condition | Most consistent | Least consistent | Gap in percentage points, 95% CI |
|---|---:|---:|---:|---:|---:|
| [Arc VCC H1](https://arcinstitute.org/tools/virtualcellatlas) · discovery | 100 | 10,365 | 61.45% | 52.50% | **8.95 [6.58, 11.32]** |
| [Replogle K562 GWPS](https://doi.org/10.1016/j.cell.2022.05.013) · replication | 97 | 5,290 | 54.75% | 50.58% | **4.17 [2.80, 5.54]** |

![Balanced direction accuracy across five groups in H1 and K562](figures/accuracy.png)

Each screen passed the [frozen test](design/01-contract.md) and the K562 analysis followed the [replication lock](design/02-replication.md). The rule required a gap of at least 2 points, positive lower confidence limits for gap and trend, half-width at most 2.5 points, ordered performance at two resolutions and all prespecified safeguards. The [ten-group ordering](figures/resolution.png) had Spearman correlations of 1.000 and 0.964. A small reversal at the low-consistency end in K562 precludes a strictly monotonic claim. The intervals are paired t intervals across conditions with reference, readouts, controls and cell context fixed. A 10,000-resample condition bootstrap gave [6.67, 11.31] and [2.80, 5.51] points. We never count genes or individual cells as independent trials.

## How much did the generated residuals add?

| New calculation | H1 | K562 |
|---|---:|---:|
| Gap for the disjoint historical mean | 10.79 points | 4.64 points |
| Gap for CellGemma’s supplied prior alone | 8.98 points | 4.23 points |
| Gap with forecasts rotated by one condition | 8.95 points | 4.15 points |
| Model signs identical to the prior on eligible entries | 99.79% | 99.47% |
| Model Pearson Δ across all matched readouts, 95% CI | 0.175 [0.144, 0.206] | 0.071 [0.046, 0.096] |
| Historical mean Pearson Δ | 0.161 | 0.082 |
| Prior alone Pearson Δ | 0.169 | 0.073 |

The [all-readout comparison](figures/overall.png) uses 17,612 and 7,387 matched features, including direct readouts and low counts. Relative to the historical mean, the model gained 0.014 Pearson Δ in H1 but lost 0.011 in K562. A zero-shift forecast also had lower mean absolute error than CellGemma in both studies. Which method looks better depends on the metric.

**Authors’ results, separate from ours.** The [Google model card](https://huggingface.co/google/cellgemma-e4b/blob/6212145e0131d3744171739ea5232afc6aaa7c76/README.md) reports unseen-perturbation Pearson Δ of 0.16 ± 0.02 on VCC and 0.45 ± 0.02 on K562. Our one pooled forecast, token cap, label construction, and projection of VCC test names without their response filter differ from the [paper’s evaluation](https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf). The numerical difference cannot adjudicate their scores.

## What the checks establish

* **Different directions drove the gap.** In H1 the increase-recall gap was +18.47 points and the decrease-recall gap was −0.57. In K562 they were +0.64 and +7.69. Only the balanced comparison replicated. [Separate recalls](figures/recall.png)
* **Measurement precision matters.** Standardizing over basal abundance left 7.17 and 3.08 points. Both disjoint cell halves and median-centered labels retained positive gaps. Control-versus-control gaps averaged −0.46 and −0.28 points. As an exploratory check, weighting controls to match each query’s batch mix left gaps of 8.98 and 4.16 points. An exploratory decomposition of unbalanced half-sample accuracy attributed only 0.37 of 8.48 and 0.20 of 3.37 points arithmetically to different rates of sign agreement between halves. This cannot rule out all assay effects. The archive ranking itself was noisy, with correlations of 0.33 and 0.17 between independently estimated halves. Individual gene ordering should not be treated as stable. [Sensitivity intervals](figures/checks.png)
* **Generation was truncated.** All 197 primary runs reached 256 tokens. The fixed first 12 in each study reproduced their prefixes at 1,024 tokens. Their gaps changed from 6.49 to 5.89 and from 2.00 to 1.98 points. Both longer-run intervals crossed zero and 22 of 24 reached the larger cap. This supports only the specified short-run analysis. All 221 decoded forecasts matched the pinned card implementation exactly.

## Scope and evidence

For each measured gene, historical similarity is the absolute mean shift divided by the root mean square shift across a disjoint reference panel. It is the cosine to the closer of two constant signed patterns. We assigned tied scores together before evaluating forecasts. The reference used 150 Arc train conditions or 135 corresponding K562 conditions. The primary panel excluded all 300 Arc assignment names as readouts and applied a historical control count floor. The analysis kept all 100 eligible test conditions in H1 and every exact K562 match. The assays supplied 132,670 and 18,521 measured test cells. Separate control pools supplied history, prompts and evaluation, accounting for 38,176 duplicated Arc control IDs.

The [H1 collection](https://arcinstitute.org/news/behind-the-data-virtual-cell-challenge) and [2022 K562 data](https://doi.org/10.5281/zenodo.13350497) are independently measured, with related experimental designs and 97 shared test identities. No query crossed into the other historical set. No duplicate aggregate shift profiles appeared among 9,700 cross-study pairs. This tests transport across these experiments. It provides no estimate for new target identities, arbitrary cell lines, or clinical settings.

The technical report describes joint training, synchronized genetic holdouts and training-derived priors. The [source audit](evidence/split_audit.json) verifies the public projections and every external input role. The release lacks a row-level trainer manifest and exact contributors to the packaged prior, including possible control reuse. Training exclusion cannot be independently certified. This is an **external-reference association conditional on the distributed checkpoint**, with no claim about memorization, mechanism or uniform gains over baselines.

[Reproduce the figures and analyses](README.md) · [Study ledger](ledger.csv) · [Review](finish_review.md)
