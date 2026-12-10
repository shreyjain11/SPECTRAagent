# AlphaGenome 2 generalizability audit

**A closer reference cell type improved AlphaGenome 2’s ranking of gene expression in two independently collected human marrow datasets.** Moving from a reference within two Cell Ontology edges to one at least seven edges away reduced mean Spearman correlation by 0.037 in development and 0.039 in replication. The genome partitions, genes and measured populations changed between datasets. The model checkpoint and the 21 available reference conditions were fixed.

**The naturally occurring variant analysis was inconclusive about distance to a gene.** Only eight distinct SNVs in six genomic blocks supported the nearest band on the benchmark chromosomes. Its directional accuracy cannot establish a general distance effect.

## Expression in human marrow

The deployment question was which reference cell population to supply when assessing expression in an annotated marrow cell type. For each measured population, we evaluated all 21 supplied reference choices on the same genes. Distances came from the Cell Ontology before scoring. Both datasets had 20 target types with support in all four distance bands. Cells with a normal annotation from the independent study contributed 136 donor-by-type profiles from nine donors and 47,873 cells. [Development collection](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE194122) · [Independent collection](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE308956) · [Cell Ontology](https://github.com/obophenotype/cell-ontology/tree/4c1a0bbd79dd148c85dbaf261c22f2a53be0d6fb)

| New calculation | Genes | 0–2 edges | 3–4 | 5–6 | 7+ | Near minus far, 95% CI |
|---|---:|---:|---:|---:|---:|---:|
| NeurIPS marrow, development | 2,147 | 0.850 | 0.826 | 0.820 | 0.814 | 0.0365 [0.0325, 0.0406] |
| Femoral marrow, replication | 2,414 | 0.825 | 0.808 | 0.797 | 0.787 | 0.0389 [0.0337, 0.0442] |

![Across-gene correlation for four reference distances in the two marrow cohorts, with uncertainty and a whole-blood baseline](figures/expression_accuracy.png)

The fixed whole-blood median-expression baseline scored 0.683 and 0.713. Each target received equal weight across bands. Paired intervals used 82 and 85 genomic blocks of 5 Mb, with donor deletion added in replication. Both lower bounds cleared the frozen 0.030 criterion. Each source-label permutation test gave *p* = 0.0005. Excluding exact cell-type matches gave contrasts of 0.0298 across 18 targets in development and 0.0388 across 20 in replication. An exploratory adjustment for both target and reference identity gave 0.0406 and 0.0366. These estimates describe the named reference choices and eligible marrow populations.

We used third-party archives of actual DeepMind v2 API outputs. The expression run explicitly requested the distilled **FOLD_1 reference-lookup model**. The development study contributed training data at other genomic positions. Development genes came from fold3, the model’s validation partition, and replication genes from fold4, its test partition. Every retained gene body cleared all expanded training windows and every replication gene was more than 1 Mb from a development gene. Two ambiguous replication row keys were excluded. The service weight checksum and per-call server receipts are unavailable. [Scored archive and producing code](https://github.com/originalhandsanitizer/context-aware-s2f-benchmark/tree/12b4ebb09584fb68f21821a8078b590fba14ce5b) · [Checkpoint documentation](https://www.alphagenomedocs.com/faqs.html) · [Source recheck](evidence/source_recheck.json)

The source archive retained genes with finite outputs across its benchmark models. The frozen eligibility rules retained 2,147 of its 2,382 development rows and 2,414 of its 2,712 replication rows. The cohorts shared four 5-Mb blocks and two target cell-type annotations. Removing all four blocks from both panels in a post hoc check gave near-minus-far differences of 0.0372 [0.0331, 0.0412] and 0.0391 [0.0338, 0.0444]. The primary result concerns ranking genes within a population. An exploratory calculation that centered each gene across cell types had much lower correlations, from 0.355 to −0.075 in development and 0.321 to −0.065 in replication. [Overlap sensitivity](evidence/review_diagnostics.json) · [Development results](results/expression_A.json) · [Replication results](results/expression_B.json)

## Natural variants and intestinal expression

We joined released AG2 all-folds reference-condition scores for naturally occurring, IBD-ascertained variants to GTEx v10 transverse-colon cis-eQTL slopes from 477 donors. We averaged observed single-cell expression tracks within each reference condition and then averaged conditions equally. The measured endpoint was the direction of a **bulk tissue association**. We included weak associations and retained each exact allele–gene match irrespective of prediction magnitude. [Score release](https://github.com/wzp24k/IBD-AlphaGenome2-Macrophage-Prioritization/tree/ac460fc8686dacd08c4dc10eec681f8a6de35cb8) · [Measurement and effect-allele documentation](https://www.ebi.ac.uk/eqtl/Data_access/)

| Exploratory direction accuracy | SNVs | Variant–gene pairs | 1-Mb blocks | AG2, 95% CI | Always predicts ALT increases expression |
|---|---:|---:|---:|---:|---:|
| Eight benchmark chromosomes | 110 | 1,167 | 47 | 52.5% [50.0%, 55.0%] | 49.2% |
| All released chromosomes | 352 | 3,857 | 161 | 50.3% [48.8%, 51.8%] | 51.0% |

Of 5,076 eligible scored allele–gene pairs, 3,857 had exact measurement matches and 1,219 were unmatched. The all-chromosome result includes the benchmark-chromosome observations. On benchmark chromosomes the near-minus-far difference was 13.0 percentage points, with a 95% interval from −32.5 to +58.5 points. Even the expanded panel contained only 39 proximal SNVs against a prespecified minimum of 100. The CEDAR confirmation outcomes stayed reserved. Ascertainment, linkage and sampling noise in the measured slopes limit interpretation. [Exploratory plot](figures/variant_direction.svg) · [Coverage gate](evidence/variant_gate.json)

**Authors’ result.** Gayoso et al. reported 43% recall at 90% sign accuracy for AG2 versus 23% for AG1-sc on 6,346 high-confidence TenK10K single-cell eQTL associations. That endpoint selected confident predictions on fine-mapped positives. The audit’s intestinal endpoint includes all matched nominal associations and uses a different tissue, model-output aggregation and metric. [Preprint, Figure 2e and Methods](https://doi.org/10.64898/2026.11.11.765857)

The broad audit stopped after the marrow contrast passed its original gates in both datasets. The per-variant distance claim remains open. [Frozen design](specs/design.md) · [Axis ledger](evidence/axis_ledger.tsv) · [Finish review](finish_review.md)
