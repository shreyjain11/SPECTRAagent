# CellGemma and measured expression shifts

**A readout’s history of staying near baseline predicted CellGemma’s absolute accuracy in two independently measured human screens.** We grouped readouts by how often their historical shift was within 0.10 log-expression units of zero. Five groups were fixed before scoring. Accuracy counts predictions within 0.10 of the measured shift. [Frozen definition](frozen/amplitude.md) · [Independent confirmation notice](frozen/confirmation.json)

| New audit result, 256-token cap | Lowest stability | Highest stability | Difference, percentage points (99.375% CI) | Matched difference (99.375% CI) | Untreated placebo difference |
|---|---:|---:|---:|---:|---:|
| K562 discovery, 97 conditions | 84.99% | 98.25% | **13.27 (11.82 to 15.03)** | 10.68 (9.56 to 12.05) | 3.92 points |
| H1 confirmation, 100 conditions | 85.70% | 99.96% | **14.26 (9.76 to 19.07)** | 11.63 (7.76 to 15.75) | 0.03 points |

Both panels passed the frozen point-effect threshold of 10 points, interval precision requirement, and controls. The H1 interval includes effects just below 10 points. Matching used 11 common expression-by-variability strata in K562 and five in H1. The placebo used 98 K562 control pseudobulks and six H1 control groups. Calibration-mean predictions had gaps of 12.49 and 14.17 points, respectively. Zero-change predictions had gaps of 6.53 and 14.53 points. This is a shared predictor of measured readout difficulty. [Accuracy curves](figures/absolute-accuracy.svg) · [Matched replay](provenance/finish-numerical-replay.json) · [K562 controls](results/A-S2-decision.json) · [H1 controls](results/B-S2-decision.json)

## Whole-profile accuracy

| New audit result | CellGemma within 0.10 | Calibration mean within 0.10 | Zero change within 0.10 | Mean Pearson Δ, CellGemma / calibration mean |
|---|---:|---:|---:|---:|
| K562 | 93.78% | 94.01% | 95.85% | 0.061 / 0.067 |
| H1 | 95.12% | 95.14% | 94.94% | 0.152 / 0.154 |

All 197 primary generations reached the token cap. A median of 113 K562 and 117 H1 readouts per condition received a numerical correction to the calibration mean. Pairing each measured profile with its own prediction changed mean Pearson Δ by −0.0008 in K562 and +0.0010 in H1 compared with pairing it with other conditions’ predictions. Both paired 99% intervals included zero. [Profile estimates and intervals](results/profile-metrics.tsv) · [Profile accuracy plot](figures/profile-accuracy.svg) · [K562 identity check](results/A-secondary.json) · [H1 identity check](results/B-secondary.json)

On 12 hash-selected conditions per study, increasing the cap from 256 to 1,024 lowered within-tolerance accuracy by 1.52 points in K562 and 0.74 in H1. All 24 prefixes matched. An exploratory K562 check at 8,192 tokens on the same 12 cases lowered accuracy from 95.93% to 86.06%, a paired decline of 9.87 points (99% CI 6.63 to 12.47). Three responses ended naturally. This check was added after viewing the shorter K562 runs. [K562 length results](results/A-summary.json) · [H1 length results](results/B-summary.json) · [Exploratory specification](frozen/publisher_length.md) · [8,192-token results](results/A-publisher-length.json)

## Which hypotheses qualified

A K562 baseline analysis motivated the five-group comparison. A tie at maximum stability among 5,054 H1 readouts left the original eight-group sensitivity inadequate. Before full model scoring or H1 test outcomes, we froze a tie-preserving eight-group check for both studies. This version retained the primary predictor and five groups. Only it advanced to confirmation. Endpoint intervals account for eight tested specifications. [Amendment](frozen/tie_repair.md) · [Exposure chronology](frozen/chronology.jsonl)

Five original hypotheses about directional recurrence, basal expression, target visibility or training-neighborhood similarity missed their K562 criteria. The intervals for matched directional recurrence and neighborhood similarity still included their meaningful thresholds. A separate continuous-error dispersion test yielded 0.0263 log units in K562 (99.375% CI 0.0246 to 0.0288), below its 0.030 threshold. H1 results for these candidates are descriptive. [Full axis ledger](results/axis-ledger.tsv) · [Continuous error](figures/continuous-error.svg)

## What was tested

CellGemma E4B generated residual expression predictions from an untreated profile and the mean response in a public calibration screen. The audit used the released BF16 weights, prompt and matching study decoder at revision `6212145e0131d3744171739ea5232afc6aaa7c76`. The primary cap was 256 tokens. A fixed hash order selected 12 conditions per study for a 1,024-token check. The model card’s example allows 8,192. [Model and decoder](https://huggingface.co/google/cellgemma-e4b/tree/6212145e0131d3744171739ea5232afc6aaa7c76) · [Frozen design](frozen/design.md)

| Measured panel | Eligible conditions | Evaluation measurements | Calibration conditions | Scored readouts | Scored condition–readout pairs |
|---|---:|---:|---:|---:|---:|
| Replogle K562, day 8 | 97 | 102 deposited promoter pseudobulks | 35 from the separate day-6 experiment | 7,346 | 712,476 |
| Arc H1, fixed test split | 100 | 132,670 measured cells | 150 from the fixed training split | 17,783 | 1,778,200 |

K562 includes all 97 measured members of the 100-target test manifest. H1 includes all 100. The independent experiments share 97 target identities, so replication concerns transport across these screens for this library. Across 9,700 pairs of measured profiles, the largest correlation on 6,962 common readouts was 0.458. The authors document supervised target holdout. Their internal minibatch records and the supervised membership of the external day-6 K562 calibration are unavailable. The 38,176 shared H1 controls were assigned disjoint roles. [Independence check](provenance/independence.json) · [Technical report, Appendix M.2.3](https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf) · [Split audit](provenance/split_audit.json) · [Collection checks](provenance/collection-check.json)

Observed shifts are differences from reserved untreated controls after library normalization and log1p transformation. Each condition has equal weight. Its directly perturbed readout is excluded. The two baselines predict zero change and the calibration mean. Intervals use 12,000 perturbation bootstrap resamples and condition on the measured readouts, reference banks, controls, decoder and sampling seed. [Panel counts](data/panel-counts.tsv) · [Replogle archive](https://doi.org/10.6084/m9.figshare.20029387.v1) · [Arc H1 data](https://arcinstitute.org/tools/virtualcellatlas)

## Authors’ benchmark results

Google reports mean Pearson Δ of **0.45 ± 0.02** in K562 and **0.16 ± 0.02** in H1, versus **0.34 ± 0.01** and **0.11 ± 0.01** for its mean-shift baseline. These are standard errors over held-out perturbation–cell-line pairs. The table omits panel counts. This audit changes the calibration source, control averaging, readouts and generation length, and includes all eligible conditions irrespective of activity. [Published model card](https://huggingface.co/google/cellgemma-e4b/blob/6212145e0131d3744171739ea5232afc6aaa7c76/README.md) · [Technical report, Table A.7](https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf)

Prior studies examined external cohorts, input formatting and null prompts. The reviewed sources contained no matching two-screen calibration-stability test. [External-cohort audit](https://doi.org/10.64898/2026.12.06.771668) · [AuditCell](https://doi.org/10.26434/chemrxiv.15013466/v1) · [Prior-search record](provenance/prior-search.json)
