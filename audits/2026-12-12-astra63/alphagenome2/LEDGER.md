# Decisions and exposure history

[Search rationale](spec/search.md) · [Original tests](spec/discovery.md) · [Expression replication lock](spec/replication.md) · [Variant check](spec/variant_replication.md) · [Additional diagnostics](spec/diagnostics.md)

| Claim and attempt | Observations and gate | Result | Disposition and next action |
|---|---|---|---|
| E · closer named reference, same measured target | A · BoneMarrowMap. 28 donors, 149 distinct similarities at 0.0001, five levels. [Gate](provenance/A_gate.json) | [Curve](results/A_curve.csv) and [criteria](results/A_metrics.json). Drop 0.213, CI 0.198–0.229 | Discovery-supported. Proceeded to independent replication. |
| E · original rule | B · GSE308956. 8 donors, 149 distinct similarities. [Gate](provenance/B_gate.json) | [Curve](results/B_curve.csv) and [criteria](results/B_metrics.json). Drop 0.326, CI 0.305–0.347 | Replicated for the fixed proxy comparison only. Closed. |
| E · finer shape and mechanism | Same A and B, exploratory | Last group rebounded in both. Uncentered correlations lack that rebound. Atlas transfers also deteriorate. [A](results/A_extra.json) and [B](results/B_extra.json) | No monotone or model-specific conclusion. More label families and a fresh transport study would be needed for localization. |
| G · physical proximity to training windows | Same A and B, matched labels, four levels, 30–47 blocks per level | [A](results/A_distance.csv) 0.332 → 0.381 → 0.382 → 0.342. [B](results/B_distance.csv) 0.460 → 0.523 → 0.519 → 0.487 | Exploratory. No consistent decline. No claim of absence. A separate matched gene-composition study would change the comparison. |
| V · sign accuracy near annotated gene starts | OneK1K. [Gate](provenance/609_gate.json). Four bands and binary repair below precision | [Curve](results/609_curve.csv) and [tests](results/609_metrics.json). Closest minus farthest 20.0 percentage points [−10.1, 50.0]. Binary 7.5 [−7.5, 22.0] | Inadequate. Continued to the prespecified independent descriptive check. |
| V · independent check | BLUEPRINT. [Gate](provenance/021_gate.json). Both designs underpowered prospectively | [Curve](results/021_curve.csv) and [tests](results/021_metrics.json). 25.2 points [−4.1, 52.2]. Binary 15.4 [3.6, 27.3] | Inconclusive. The positive binary point estimate cannot rescue A or clear the effect margin. A full explicitly versioned variant archive with broader distant coverage and a fresh study is needed. |
| Newly encoded cell state, unseen training condition or causal variant recovery | No such split or complete truth in the eligible cache. Expression-conditioned marrow arm has different inputs. The official variant resource is effect-filtered | No score for these claims | Unassessed. Require a checkpoint with documented context exclusions, or unbiased variant outputs and fine-mapped positives and controls. |

## Why the tests ended here

E met both stages of the original conjunction. Further searching for a positive axis was unnecessary. Its performance curves contain the fixed and secondary baseline series as well as finer resolutions. The FOLD_1 training gate, proxy support, paired precision, expansion, influence, partial slope, permutation and sensitivity rules passed. Joint donor and chromosome resampling after the main analysis gave intervals of 0.171–0.251 and 0.280–0.362. Limiting to well-covered classes, removing erythroid references, and using a donor-specific menu retained the endpoint direction. All such later checks are descriptive. No additional findings were accepted.

V exhausted the 361 eligible keys in the untreated files. Only 24 keys were distant enough for the last band even before matching. The minimum was 35 clusters. Expected binary half-widths 0.192 and 0.168 exceeded 0.14. The evidence does not justify switching to validation chromosomes, stimulated predictions or alternate boundary choices. Further cohorts measured on the same keys cannot increase that four-band ceiling. No claim is made that compute was exhausted.

## Timeline

Times are UTC on 13 December 2026, corresponding to the evening of 12 December in Chicago. Work was performed by a single controller. The model paper and published summaries were known. Source inspection included pinned scripts, cache metadata and a cell-invariant reference for identification. Expression archive objects containing outcomes were loaded for metadata and matching. The evaluated outcomes came only from the external studies. No A or B raw expression matrix was scored before locking the relevant panel. Reference counts on training cores were available for level and precision checks. Confirmation files could be transferred before use. Indexing QTL ranges and reading join keys for eligibility did not expose numerical associations to selection.

| UTC | Recorded action |
|---|---|
| 00:13–00:25 | Paper, access, source and cohort screens. Fixed crosswalk, endpoints and error rules in discovery.md and mapping.csv before A. |
| 00:27:03 / 00:29:00 | [A gate](provenance/receipt_before_A.json) and [result](provenance/receipt_after_A.json). A metadata check initially stopped on a pandas name collision and was corrected before scoring. |
| 00:30:17 / 00:31:01 | [B gate](provenance/receipt_before_B.json) and [result](provenance/receipt_after_B.json). B outcome access began after the lock. The first pass stopped at overlap validation because a local gene-ID array had object dtype. Reading the same saved gene manifest fixed serialization. All five already written result tables were byte-identical. No rule changed. |
| 00:33–00:40 | Additional controls included the measured atlas, source composition, matched target support, joint chromosome and donor uncertainty, and sign check. These reused A and B. |
| 00:34:30 / 00:34:50 | [OneK1K gate](provenance/receipt_before_609.json) and [estimates](provenance/receipt_after_609.json). |
| 00:38:34 / 00:38:41 | [BLUEPRINT gate](provenance/receipt_before_021.json) and [estimates](provenance/receipt_after_021.json). |
| 00:39–00:44 | Reverified membership, secondary evidence and scored rows. Replayed the analysis in a new directory from verified source bytes. Matched all 26 result files. This replay supplies no new independent observation. |

## Finish execution log

The experiments above predate the [finish review](finish_review.md). Times below are UTC on 13 December 2026. Each cycle rechecked the same frozen criteria, exposure order, panels, independence, source roles and remaining work. Post-review computation used a single CPU process per command, existing verified inputs and scratch intermediates. The checks were budgeted at five minutes per pass with a fallback to per-panel verification.

| UTC | Command or action | Evidence, decision and next action |
|---|---|---|
| 00:47:23–00:48:39 | `curl -fsSL --max-time 50 https://spectra.yashaektefaie.com/finish.md` and `sha256sum finish.md protocol.md` | Both digests matched supplied copies. Reread protocol, criteria, sources and results. Queue a fresh source and membership check. |
| 00:48:52–00:49:16 | `python src/validate.py full` | [Reconstructed coverage](provenance/closure_checks.json) and replayed four receipt chains, using the original split, cohort and QTL data. Both E gates passed again. Four-band and binary V gates remained inadequate. Queue independent fold boundary, control and raw overlap checks. |
| 00:49:21–00:50:53 | Inspect original label names and test partial core overlaps, then `python src/review.py` | No cross-role overlap in the external feature genes. First full check encountered the old object-encoded gene vector in A scratch data. Kept safe loading and queued a fresh aggregation with the fixed serializer. |
| 00:51:00–00:51:47 | `python src/score.py A`, `python src/score.py B`, `python src/review.py` | Original outcome receipts still matched. Reconstructed all 5,780 comparisons, control inputs, catalogue keys and cell profiles. [Check](provenance/review_checks.json) found no conflicting role, identical cell profile or near-duplicate aggregate. Maximum score discrepancy below 6 × 10⁻¹³. Added [observed label coverage](provenance/mapped_labels.csv). Preserve the claim and compare replay outputs. |
| 00:51:35–00:53:07 | `python src/replay.py NEW_OUTPUT VERIFIED_CACHE` in separate directories, followed by `cmp` on review checks and label coverage | All 26 result files, 588 indexed ranges and both new evidence files matched. Two notebooks ran. No new independent observations or tests. Keep E accepted only under its lock. Proceed to final gate and archive integrity checks. |
| 00:53:13 | Check relative document links and reread the [gate table](finish_review.md) against the results | No missing linked evidence. The prospective claim passed on both independent measurements. The failed variant precision and all remaining limits stay explicit. No required claim needs a new experiment. |

The live protocol SHA-256 was `bcc1f667f326707aa3fcc45ca14ee6f6cccaf36d996ce830c9e7eddaee3a366e`. The live finish review SHA-256 was `da2c334809065c942717851988b84e008f1504b23e218218cbaf816cfd394d25`.

## Feasibility and prior work

The pinned prediction commit resolved to a third-party cache rather than the DeepMind client repository. The [official V2 downloads page](https://deepmind.google.com/science/alphagenome/downloads) advertised a 3.2 GB archive. HEAD, ranged and full requests for the public V2 zip returned HTTP 500. The paper also describes effect filtering. Searches of public model documentation, GitHub, Hugging Face and Zenodo yielded the additional control archive. The variant task retains weaker provenance and the selection boundary. No V1 substitution was made.

A first full GEO transfer was superseded by the 102 MB metacell file. A slow single-stream matrix transfer was changed to verified byte ranges. One incomplete QTL response and early attempts before all ranges arrived stopped without dropping records. Resumable retrieval completed 285 and 303 ranges. Timing and storage are step constraints only. Logs and caches remain outside the bundle.

The paper, [reference guide](https://www.alphagenomedocs.com/colabs/v2/choosing_a_condition.html), benchmark and [independent context study](https://doi.org/10.5281/zenodo.24494903) provide relevant prior work. A targeted search for AlphaGenome 2 marrow reference mismatch, proxy transfer, Scooby and Bolero did not identify this particular ordered within-target comparison on the two cohorts. This is a bounded literature check, not a priority claim.
