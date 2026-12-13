# PIE predicts expression direction better when training responses agree

**A shared pattern in two K562 experiments.** For perturbations already measured in at least two training lines, Arc PIE recovered the direction of the expression change much better when those responses agreed. A simple average of the training responses showed almost the same gradient. This is a finding about difficulty across known perturbations in two separately collected screens of one cell line.

![Accuracy against projected agreement, with pointwise confidence intervals](figures/accuracy.png)

## New calculations

I ran the original [PIE K562-held-out checkpoint](https://huggingface.co/arcinstitute/PIE_replogle_wdataset/tree/055c7a2cabdaff5659121c64fa2b609c231fc5be/k562) without fitting. The analysis estimates a K562 profile from training responses adjusted for unperturbed expression in K562. It compares that estimate with an omitted training response, repeating for every available training line. This **projected agreement** uses no K562 response. Accuracy is cosine similarity between the predicted and measured changes across genes, excluding the directly perturbed gene. Higher is better.

| K562 experiment | Perturbations | PIE, highest agreement fifth | PIE, lowest fifth | Difference (98.75% CI) | Same difference for training mean (95% CI) |
|---|---:|---:|---:|---:|---:|
| Day 6 essential, development | 698 | 0.523 (140) | 0.091 (142) | 0.432 [0.387, 0.476] | 0.427 [0.394, 0.460] |
| Day 8 genome-wide, replication | 931 | 0.475 (184) | 0.113 (188) | 0.362 [0.322, 0.403] | 0.366 [0.335, 0.396] |

Parentheses in the fifths give sample sizes. The prespecified meaningful gap was 0.08. Both multiplicity-adjusted and bootstrap lower bounds exceeded it. Ten-level rank correlations were 1.00 and 0.988, with a small middle reversal on day 8. Uncertainty is across perturbations conditional on these experiments. The two screens were analyzed separately.

**PIE did not outperform the mean on average on this endpoint.** Among eligible cases the paired difference was −0.00001 on day 6 (95% CI −0.006 to 0.006) and −0.014 on day 8 (−0.020 to −0.008). Direction and magnitude gave different pictures. The highest-agreement fifth had larger measured responses and **higher** PIE root mean square error by 0.034 and 0.043 log-normalized units. [See the paired comparisons](figures/paired_and_error.png).

## What the checks establish

* Adjusting for training-line composition, cell counts and basal expression left gaps of 0.426 and 0.346. Subtracting average mismatched-pair alignment left 0.331 and 0.242. On day 8, using 30 cells per perturbation still gave 0.284 (exploratory 95% CI 0.256–0.312).
* More consistent training responses also had more repeatable measurements. Day-8 split-half similarity was 0.476 versus 0.193 in the extreme fifths. Conditioning additionally on training strength and repeatability reduced the gap to 0.148. This limits interpretation about noise-free accuracy.
* The unscaled training-only agreement gave almost identical ordering (rank correlation above 0.999 in each screen). The evidence mainly concerns consistency among training lines. The separate [basal-expression hypothesis](figures/basal_match.png) was inconclusive on day 6.

## Coverage and limits

PIE scored all 884 published unseen-context cases. The 186 with only one training line lack a disjoint comparison. Their mean cosine was 0.323, versus 0.306 for the 698 eligible cases. The intended external Orion panel had only 393 independent units and failed the precision gate before scoring. The replacement [day-8 dataset](https://doi.org/10.5281/zenodo.7041849) supplied 931 of 944 multi-source perturbations after the 30-cell minimum.

The [original deposit](https://doi.org/10.25452/figshare.plus.20029387.v1) distinguishes the two experimental collections. Among the day-8 cells used, 87 had [barcode strings also present on day 6](evidence/barcodes.json). None matched on counts. No duplicate cell fingerprints or near-identical aggregate changes were found. The experiments share a lab and 694 scored symbols. Among the other 237 day-8 cases the exploratory gap was 0.267. Neither screen tests new perturbations, another lab, or the effect of changing cell lines for the same perturbation.

**Authors’ comparison.** Verma, R. et al. (2026), [PIE: Generalizing perturbation effects across unseen perturbations, contexts and datasets](https://doi.org/10.64898/2026.10.02.756297), report gains in differential-expression average precision. I averaged their [released scores](evidence/authors_check.json) and obtained 0.42221, including the target. Fresh inference gave 0.42222 over the same 884 cases. This is a separate endpoint from the cosine audit. [Methods](METHODS.md) · [Ledger](LEDGER.md) · [Provenance](provenance.json) · [Finish review](finish_review.md)
