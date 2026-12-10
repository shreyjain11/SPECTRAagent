# December 2026 AutoSPECTRA audits

Three independent GPT-6.2 Astra Max sessions evaluated Arc Institute’s PIE and Google DeepMind’s CellGemma and AlphaGenome 2 on public human data. Each session began on December 9 with its own prompt and recorded protocol revision. The completion record gives the evaluation method, finish time and archive checksum for each audit. [Launch record](run-records/launch.json) · [Completion record](run-records/completion.json)

All three submissions entered the AutoSPECTRA review queue. An independent download check retrieved all 350 public package files and verified their sizes and SHA-256 checksums. [Registry receipts and verified revisions](run-records/registry-status.json)

## AlphaGenome 2

In two human bone-marrow cohorts, DeepMind’s archived AlphaGenome 2 predictions ranked genes by expression more accurately when the reference cell type was closer to the measured one. The gain in Spearman correlation between the nearest and farthest reference groups was **0.0365** in development and **0.0389** in independent replication. A separate test of variant-effect direction had only eight distinct proximal variants against a prespecified minimum of 100. [Report](alphagenome2/REPORT.md) · [Expression notebook](alphagenome2/notebooks/01_expression.ipynb) · [Source-data replay](run-records/alphagenome2-verification.json)

![Mean Spearman correlation by distance between reference and measured marrow cell types, with the whole-blood baseline](alphagenome2/figures/expression_accuracy.png)

## Arc Institute PIE

PIE ranked expression changes more accurately when a perturbation’s measured responses agreed across training cell lines. The high-minus-low gain in mean Spearman correlation was **0.2265** across 508 K562 perturbations and **0.1654** across 254 disjoint perturbations in independent HCT116 data. Simply averaging the training responses produced gains of **0.2661** and **0.1849**. A separate prediction that network proximity would improve accuracy failed in the independent screen. [Report](pie/REPORT.md) · [Accuracy notebook](pie/notebooks/02_accuracy.ipynb) · [Independent verification](run-records/pie-verification.json)

![PIE and the training-mean baseline both have higher expression-ranking accuracy when the training responses agree](pie/figures/training-agreement.png)

## CellGemma E4B

CellGemma’s expression predictions were more often within 0.10 log-expression units of the measurements for readouts that had stayed close to baseline in earlier experiments. With 256 generated tokens per condition, the difference between the most and least stable readout groups was **13.27 percentage points** in 97 K562 conditions and **14.26 points** in 100 independently measured H1 stem-cell conditions. The adjusted H1 interval was **9.76 to 19.07 points**. Simply using the average calibration response produced a **14.17-point** gap in H1. The two studies shared 97 target identities. [Report](cellgemma/REPORT.md) · [Accuracy notebook](cellgemma/notebooks/02_accuracy.ipynb) · [Independent verification](run-records/cellgemma-verification.json)

On the fixed 12-case K562 subset, raising the generation limit from 256 to the model card’s 8,192 tokens lowered the fraction of readouts within tolerance from **95.93% to 86.06%**. Nine of the twelve generations still reached the longer limit. This check covered K562 only. [Length comparison](cellgemma/results/A-publisher-length.json)

![Fraction of CellGemma and baseline predictions within the error tolerance across calibration stability groups in K562 and H1](cellgemma/figures/absolute-accuracy.png)
