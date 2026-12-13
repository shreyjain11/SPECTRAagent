# Repeat of the December 9 tests

These checks ask whether the original numerical findings survive when the model version, examples, groups, outcomes and metrics are held fixed. The earlier results are already public. This repeat cannot provide a new independent cohort or evidence about which auditor is better. The [new one-prompt audits](../README.md) were run separately.

The reference is the [December 9 release](../../2026-12-09/README.md) at commit `f9bd7a64dc04434c5a60b34b825e498cbbd0a46b`. Before staging, all 350 files in the three extracted packages were matched to this version. All numerical work for the repeat ran on NVIDIA GB10 Sparks.

## PIE

The replay used Arc's released K562-held-out weights. After a 16-profile calibration, it generated 998 discovery profiles and 1,332 replication profiles. The analysis used the original panel membership, cross-study allocation, fixed transfer comparator, cluster bootstrap and decision rule. All 14 output archives, including calibration, matched their original SHA-256 values. All six comparison tables matched by value. The [independent calculation](pie/score_replay.json) checked all 2,330 profile scores and defined baselines directly against observations to within 5 × 10⁻¹¹.

| Training agreement, upper two fifths minus lower two fifths | Eligible identities | PIE change in Spearman, 98.33% CI | Training-mean change |
|---|---:|---:|---:|
| K562 | 508 | +0.2265 [0.1990, 0.2532] | +0.2661 |
| HCT116 | 254 | +0.1654 [0.1280, 0.2036] | +0.1849 |

High agreement identified easier profiles for both methods. The separate network hypothesis failed its independent test. Its replication gap was +0.00145 [−0.00811, +0.01117], below the specified useful effect of 0.06.

The first engineering check processed each study in one call at batch size eight. This preserved the agreement result, but changed 64 of 1,332 replication Spearman scores by up to 0.000263. Restoring the original 192-profile call boundaries and shorter final calls reproduced every output hash. Both records are retained. The exact-slice comparison is the matched replay.

[Inference receipts](pie/inference.json) · [Table comparisons](pie/differences.json) · [Single-call sensitivity](pie/single-call.json) · [Recomputed intervals](pie/verify.json) · [Original protocol and scripts](../../2026-12-09/pie/README.md)

## AlphaGenome 2

The model inputs are third-party archives of real DeepMind V2 FOLD_1 reference predictions already used on December 9. We repeated the source joins, panel construction, outcome aggregation and scoring. No new AlphaGenome API call was made for this replay. The two analyses covered 20 target cell types each. The intervals condition on the tested cell populations.

| Near (0–2 ontology edges) minus far (7+ edges) | Genes | Genomic blocks | Spearman difference, 95% CI |
|---|---:|---:|---:|
| NeurIPS marrow | 2,147 | 82 | +0.0365 [0.0325, 0.0406] |
| Femoral marrow, nine donors | 2,414 | 85 | +0.0389 [0.0337, 0.0442] |

All 33 archived inputs passed the original checksums. On the Linux Spark, the rebuilt gene-panel digest differed because a numerical linkage diagnostic changed by at most 1.78 × 10⁻¹⁵. The original receipt correctly blocked scoring. We verified every gene, coordinate, fold, exclusion, block, eligibility decision and pair, along with the discovery decision, before using the original release code to issue a separate replay receipt. None of the 5,094 panel rows changed membership. The two original expression contrasts were recovered to 15 decimal places. Across the five comparison tables, the largest numerical difference was below 8 × 10⁻¹⁵. All 3,857 secondary variant scores matched. That analysis remains exploratory.

The main replay used Python 3.13.2 and all 12 pinned dependencies. An earlier Python 3.12.3 check is included for comparison.

[Input checks](alphagenome2/verified-inputs.json) · [Panel check](alphagenome2/panel-check.json) · [Table comparisons](alphagenome2/differences.json) · [Second runtime](alphagenome2/python312.json) · [Original protocol and scripts](../../2026-12-09/alphagenome2/README.md)

## CellGemma E4B

All three shards and the model configuration matched the published revision. We generated the same 97 K562 and 100 H1 primary cases from the frozen panels, then checked the original 24 forecasts at 1,024 tokens and 12 K562 forecasts at 8,192 tokens. Every one of the **233 unique token-stream hashes** matched, as did all 11 compared tables. The two Sparks both contributed batches. If a batch was received twice, the controller checked identity and counted the cases once.

The December 9 question concerned **absolute accuracy**. The outcome was the fraction of eligible readouts whose predicted shift fell within 0.10 log-expression units of the measured shift. The groups used historical stability near zero.

| Most stable minus least stable | Conditions | CellGemma gap, percentage points [99.375% CI] | Calibration mean gap |
|---|---:|---:|---:|
| K562 | 97 | +13.27 [11.82, 15.03] | +12.49 |
| H1 | 100 | +14.26 [9.76, 19.07] | +14.17 |

On the same 12 K562 length-check cases, absolute accuracy changed from 95.93% at 256 tokens to 86.06% at 8,192. Nine of the 12 reached even that larger cap. This small development check concerns those cases and that metric. The new [directional analysis](../cellgemma/REPORT.md) asks a different question.

[Checkpoint](cellgemma/checkpoint.json) · [Table comparisons](cellgemma/differences.json) · [K562 score checks](cellgemma/verify-A.json) · [H1 score checks](cellgemma/verify-B.json) · [Length checks](cellgemma/verify-length.json) · [Original protocol and scripts](../../2026-12-09/cellgemma/README.md)

## How to verify and reproduce

**Compact verification** uses only Python 3.11 or newer and this checkout. Run the following from this directory. It checks the comparison receipts against the published tables and the original model and batch inventories. This does not rerun inference.

```sh
python verify_replay.py
```

**Full reproduction** starts with a separate copy of each original study directory. Follow its linked README for data, licensing, model setup, exposure gates and scoring. Keep results and predictions outside the reference checkout. This repeat reused checksum-bound checkpoints, source caches and the published condition panels. It generated new PIE predictions and new CellGemma token streams, and rebuilt AlphaGenome scores from archived predictions. Reusing already exposed data cannot test outcome blinding.

- For PIE use [batches.py](batches.py) from a prepared copy of the original PIE directory. Run its stages `calibration`, `A` and `B` in the places where the README invokes inference. Keep the original gate between A and B. Move the earlier release receipt outside that copy before issuing the replay receipt. The helper reads the original call boundaries in provenance.json.
- For CellGemma set AUDIT_SOURCE and AUDIT_WORK in the prepared copy, with an empty generations directory. Invoke the helper with `--weights /path/to/checkpoint` in the inference environment. The stages are `A-256`, `A-1024`, `B-256`, `B-1024` and `A-8192`. Use the original confirmation file for B. Decode and rescore each panel with the original analysis environment. The seed resets at each batch. The schedule excludes calls that previously failed before supplying any examples.
- The helper prints the commands unless `--execute` is supplied. For example, `python /path/to/replay/batches.py A --execute` runs PIE discovery in its prepared directory.
- For AlphaGenome 2 use the original requirements, input manifest and source replay instructions. To handle numerical serialization differences, check the panel as recorded in [panel-check.json](alphagenome2/panel-check.json). Require identical folded row identities, all non-diagnostic columns, source pairs, design hashes and passing discovery decision. The maximum linkage diagnostic difference allowed for this check was 10⁻¹². Preserve the old receipt separately and rerun the release step in the copy before proceeding.
- After recomputing a study, run [compare_replay.py](compare_replay.py) in the numerical environment. For example, from this directory use `python compare_replay.py pie ../../2026-12-09/pie /path/to/recomputed-pie comparison.json`. The same command accepts `cellgemma` and `alphagenome2`. Tables are joined by case keys and checked for duplicate rows, coverage, missingness and value changes. A false exact-equality field can reflect floating-point roundoff, so inspect the maximum errors as well.
