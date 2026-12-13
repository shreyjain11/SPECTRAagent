# AlphaGenome 2 loses cell-specific accuracy with distant proxy labels

**A replicated result for a limited use case.** In a stress test that deliberately substituted a different catalogue cell type for each marrow population, the four closest alternatives preserved more of its expression pattern than the four farthest. This held in two independently collected datasets. It does not establish how the model handles a cell type withheld during training. The natural-variant analysis was inconclusive about distance.

![Expression accuracy by similarity to alternative marrow references](figures/reference_transfer.png)

## What changed when the label changed

For a given donor and measured cell type we held the genes and measurements fixed and varied which archived prediction we used. All ten target labels were available. For each of ten target classes we used **all 20 other references**. We ranked them using expression similarity in an outside [marrow atlas](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE194122) on 11,336 genes in training regions. No test-gene expression or AlphaGenome scores set these ranks.

The outcome is Pearson correlation across held-out genes after subtracting each gene’s average log expression across cell types. It measures whether the right genes are relatively high or low in that cell type. Negative values indicate opposite deviations. All results below are new calculations. Intervals are paired 95% Student intervals across donors for differences, and donor intervals for levels.

| Human marrow panel | Donors · cells · genes | Matched label | Closest four alternatives | Farthest four alternatives | Drop [95% CI] |
|---|---:|---:|---:|---:|---:|
| [BoneMarrowMap](https://doi.org/10.1158/2643-3230.BCD-24-0342) · development | 28 · 72,023 · 1,301 | 0.361 | 0.169 | −0.044 | **0.213 [0.198, 0.229]** |
| [GSE308956](https://doi.org/10.1038/s41590-026-02668-3) · replication | 8 · 29,720 · 1,306 | 0.498 | 0.232 | −0.094 | **0.326 [0.305, 0.347]** |

Mean similarity fell from 0.942 to 0.826 and from 0.943 to 0.828. Accuracy recovered partly in the last group in both panels. **The decline was uneven.** The matched label was a separate reference point. Overall expression correlations without centering fell by just 0.037 and 0.051 between the alternative groups. [View both readouts](figures/specificity.svg).

Every donor had a positive closest-minus-farthest contrast. Both lower limits exceeded the frozen 0.05 margin. Resampling 145 genomic blocks separately gave intervals of 0.186–0.239 and 0.296–0.356. Ranked scores, depth matching, source adjustment and dropping individual labels retained the direction. The fixed no-change and gene-length controls cannot distinguish labels. A further check using measured profiles from the outside atlas in place of predictions gave drops of 0.219 and 0.347. **This difficulty is shared with transferring measured profiles.** It cannot be attributed uniquely to AlphaGenome 2.

Only seven distinct sources contributed to the farthest group. One target class had just one eligible replication donor. Restricting both panels to the seven classes represented in at least half of each study’s donors still gave drops of 0.238 and 0.316. Inference concerns this menu, gene panel, label mapping and sampling scheme. Cohort differences in depth, cell selection and annotation can affect absolute correlations. Correct-label accuracy [did not decline consistently with physical distance](figures/genomic_distance.svg) from training regions.

## Naturally occurring variants

We compared signed V2 predictions made with **untreated** control monocytes to nominal alternate-allele associations from two external resting-monocyte studies. Of 930 archived control pairs, 361 SNV–gene pairs were on the authors’ variant test chromosomes. Exact matches numbered 216 and 323. One and two lacked finite scores, respectively. No significance filter was applied.

| Measurement study | Agreement | 95% genomic cluster interval | Always positive |
|---|---:|---:|---:|
| [OneK1K](https://pubmed.ncbi.nlm.nih.gov/35389779/) · 560 donors | 132/215 (61.4%) | 54.2–68.1% | 48.8% |
| [BLUEPRINT](https://pubmed.ncbi.nlm.nih.gov/27863251/) · 191 donors | 197/321 (61.4%) | 55.9–67.0% | 50.8% |

![Variant sign agreement in four distance groups](figures/variant_direction.png)

These estimates are **exploratory**. The archive was preselected in another study. The two measurements share 207 scoreable pairs. The farthest group contained only 13 and 16 pairs. Even a prespecified two-group repair missed the prospective precision requirement in both studies. Neither curve establishes a distance effect. Marginal associations can reflect linkage and sampling noise. This comparison gives no estimate of causal recall or general accuracy across human variants.

## Which model and which evidence

We used [archived V2 API expression outputs](https://github.com/originalhandsanitizer/context-aware-s2f-benchmark/tree/12b4ebb09584fb68f21821a8078b590fba14ce5b) explicitly bound to FOLD_1. Its validation and test folds are jointly excluded. Only the test block was used. The [variant archive](https://doi.org/10.5281/zenodo.24494903) used the documented V2 default, implying ALL_FOLDS without an explicit version argument. Neither source supplies a server build digest. No fresh inference was run.

**Authors’ results for context.** [Gayoso et al., Fig. 2](https://doi.org/10.64898/2026.11.11.765857) reported median 34% cell-specific expression variance explained across 51 groups and 30% recall at 90% precision for TenK10K causality across 6,346 positive examples. Those endpoints differ from both audit estimates.

[Methods and evidence](PROVENANCE.md) · [Decision ledger](LEDGER.md) · [Reproduction](README.md) · [Finish review](finish_review.md)
