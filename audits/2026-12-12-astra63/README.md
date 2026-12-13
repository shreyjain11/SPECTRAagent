# AutoSPECTRA with GPT-6.3 Astra Max

**December 12, 2026 · Arc PIE, CellGemma E4B and AlphaGenome 2**

All three audits found a way to tell which cases would be easier to predict in a second experimental dataset. **Simple baselines showed similar changes in accuracy in every study.** That limits what the results say about the benefits of the foundation models themselves.

CellGemma offers the clearest example. In the K562 replication, its directional accuracy was 4.17 percentage points higher on readouts with consistent historical changes. Rotating predictions across conditions left a 4.15-point gap. On 99.47% of eligible entries, the forecast had the same sign as the supplied starting prediction. The grouping identifies which readouts are predictable even when the forecast is paired with the wrong condition.

[CellGemma report](cellgemma/REPORT.md) · [PIE report](pie/REPORT.md) · [AlphaGenome 2 report](alphagenome2/REPORT.md) · [Fixed-condition replay](replay/README.md) · [Run and verification records](run-records/README.md)

![CellGemma balanced prediction accuracy by historical consistency](cellgemma/figures/accuracy.png)

## What replicated in the fresh audits

Each row compares accuracy on two groups chosen before evaluating the corresponding measurements. Positive values mean the easier group had higher accuracy. The endpoints have different units and should be read separately.

| Model and comparison | Development gap | Replication gap and interval | Same replication comparison with a baseline |
|---|---:|---:|---:|
| [CellGemma](cellgemma/figures/accuracy.png) · most versus least directionally consistent fifth of readouts, balanced direction accuracy | +8.95 points in H1 | **+4.17 points** [2.80, 5.54] in K562 | +4.23 points with the supplied prior, +4.64 with the historical mean |
| [PIE](pie/figures/accuracy.png) · highest versus lowest fifth of training-response agreement, cosine similarity to measured changes | +0.432 on day 6 | **+0.362** [0.322, 0.403] on day 8 | +0.366 with the training mean |
| [AlphaGenome 2](alphagenome2/figures/reference_transfer.png) · four closest versus four farthest alternative cell-type labels, Pearson correlation of cell-specific deviations | +0.213 in BoneMarrowMap | **+0.326** [0.305, 0.347] in femoral marrow | +0.347 with profiles from an independent atlas |

The intervals are 95% across conditions for CellGemma, 98.75% across perturbations for PIE after the prespecified adjustment, and 95% across donors for AlphaGenome 2. Each baseline column compares the same two groups using only that baseline. A large gap can occur even if average accuracy is low.

### Where the evidence stops

- **CellGemma.** The two screens had 100 H1 and 97 K562 conditions. The 97 test identities overlap. All 197 primary generations reached the 256-token cap. The 24 longer runs reproduced those prefixes, but their separate contrasts were imprecise. [Accuracy notebook](cellgemma/02-accuracy.ipynb) · [Verification](run-records/cellgemma-verification.json)
- **PIE.** Agreement could be measured in 698 of 884 initial cases. The independent day-8 measurement used 931 cases. The screens share a laboratory, K562 background and 694 identities. On day 8 the model trailed the training mean by 0.014 cosine units on average. The proposed Orion panel missed the precision gate before scoring. Basal expression failed the discovery rule. [Replication notebook](pie/notebooks/02_replication.ipynb) · [Verification](run-records/pie-verification.json)
- **AlphaGenome 2.** This analysis used third-party archives of V2 FOLD_1 predictions. All 28 discovery and eight replication donors showed a positive closest-minus-farthest difference, with some recovery in the last group. The comparison concerns alternative catalogue labels. The natural-variant analysis remained exploratory because distant comparisons were too sparse. [Expression notebook](alphagenome2/notebooks/01_expression.ipynb) · [Verification](run-records/alphagenome2-verification.json)

## What stayed the same

The three one-prompt audits reused the [December 9](../2026-12-09/README.md) scientific prompts and both protocol files byte for byte. GPT-6.3 Astra ran at Max with the default tier requested and both fast modes disabled. Heavy computation ran on the two Sparks. PIE and CellGemma used fresh inference. AlphaGenome 2 used archived outputs as before.

The original prompts allow the auditor to choose its tests. The new analyses changed some endpoints and panels. In particular, CellGemma now starts with H1, PIE now measures cosine similarity, and AlphaGenome 2 now measures cell-specific expression after centering. These estimates cannot be compared directly with the magnitudes from December 9.

For a like-for-like comparison we separately [repeated the original analyses](replay/README.md) using the earlier inputs, scores, intervals and decision rules as references. All 14 PIE output archives and all 233 CellGemma token hashes matched. AlphaGenome 2 differed by less than 8 × 10⁻¹⁵ across the checked numerical tables. Those controls establish numerical reproducibility on the original data. One autonomous run per model cannot establish whether one auditor is generally better than another.

## Verify this checkout

From this directory, run `python verify.py` with Python 3.11 or newer. Add `--numerical` with NumPy, pandas and SciPy installed to reconstruct the primary estimates and intervals from the included compact data. The individual reports link to the original model and data sources. See the [PIE paper by Verma et al.](https://doi.org/10.64898/2026.10.02.756297), [CellGemma attribution and license](cellgemma/NOTICE.md) and [AlphaGenome 2 source details](alphagenome2/PROVENANCE.md) for reuse conditions.
