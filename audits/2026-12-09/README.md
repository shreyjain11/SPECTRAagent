# December 2026 AutoSPECTRA audits

Three independent GPT-6.2 Astra Max sessions began on December 9 to evaluate Arc Institute’s PIE and Google DeepMind’s CellGemma and AlphaGenome 2 on public human data. The launch record identifies the auditing agent, start time, protocol revision and original prompt for each session. [Launch record](run-records/launch.json)

## AlphaGenome 2

In two human bone-marrow cohorts, the model ranked genes by expression more accurately when given a cell type closer to the measured one. The gain in Spearman correlation between the nearest and farthest reference groups was **0.0365** in development and **0.0389** in independent replication. A separate test of variant-effect direction had only eight distinct proximal variants against a prespecified minimum of 100. [Report](alphagenome2/REPORT.md) · [Expression notebook](alphagenome2/notebooks/01_expression.ipynb) · [Source-data replay](run-records/alphagenome2-verification.json)

![Mean Spearman correlation by distance between reference and measured marrow cell types, with the whole-blood baseline](alphagenome2/figures/expression_accuracy.png)

The Arc PIE and CellGemma audits are in progress.
