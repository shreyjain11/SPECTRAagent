# How the comparison was run

Each model received its own one-turn AutoSPECTRA audit on December 12, 2026, Chicago time. See the [launch record](launch.json) for UTC times, hashes, auditor configuration and completion counts. Model and reasoning effort were checked against each actual turn. We requested the default service tier, explicitly disabled both fast switches and ignored user configuration. The turn record did not expose a separate provider-side speed receipt.

| Input | PIE | CellGemma | AlphaGenome 2 |
|---|---|---|---|
| Exact original prompt | [Prompt](../../2026-12-09/run-records/pie-prompt.md) | [Prompt](../../2026-12-09/run-records/cellgemma-prompt.md) | [Prompt](../../2026-12-09/run-records/alphagenome2-prompt.md) |
| Updated compute instructions | [PIE](pie-compute.md) | [CellGemma](cellgemma-compute.md) | [AlphaGenome 2](alphagenome2-compute.md) |
| Design file observations | [PIE](pie-plan-observations.json) | [CellGemma](cellgemma-plan-observations.json) | [AlphaGenome 2](alphagenome2-plan-observations.json) |
| Independent checks | [PIE](pie-verification.json) | [CellGemma](cellgemma-verification.json) | [AlphaGenome 2](alphagenome2-verification.json) |

## Matched and changed conditions

The two [protocol](https://spectra.yashaektefaie.com/protocol.md) and [finish](https://spectra.yashaektefaie.com/finish.md) files and all three scientific prompts were byte-identical to the earlier run. The prompts let the auditor choose and freeze its own tests. Each session started from an isolated directory, with separate scratch storage and no supplied previous results. Memories, apps, plugins, hooks and agent delegation were disabled. The sessions could consult public sources. Web access means the absence of all possible previous exposure cannot be proven.

We changed the auditor from GPT-6.2 Astra Max to GPT-6.3 Astra Max. The Codex CLI changed from 0.174.0-alpha.17 to 0.177.1. This time Spark compute was available from the outset. The compute notes supplied upstream asset revisions, prepositioned software and checkpoint files where applicable, and CellGemma's sampling settings. They did not supply prior findings, axes or decisions. The local compute bridge and its connection details are private. A separate [fixed analysis replay](../replay/README.md) measures numerical reproducibility. No outcomes from that replay were fed back to the auditors.

The design observations describe when a matching file digest was first seen on the controller. They are subject to polling and transfer delay. Refer to the scientific packages for the designs, evidence of data access order and any changes. Audit scripts and reports in the three model directories are the extracted scientific submissions. Private event logs, SSH settings, model weights, participant-level records and full expression matrices are excluded.

## Independent numerical verification

Run these commands from this directory with NumPy, pandas and SciPy. Use the versions in the study requirements. Each command verifies the included primary outcome tables and uncertainty estimates. The output is the independent_calculation field of that model's verification record.

```sh
python check_fresh.py pie ../pie pie-check.json
python check_fresh.py cellgemma ../cellgemma cellgemma-check.json
python check_fresh.py alphagenome2 ../alphagenome2 alphagenome2-check.json
```

PIE uses a separate join of the prospective fifths to identity-level scores. CellGemma recomputes balanced accuracy from signed predictions and measurements, with half credit for ties. AlphaGenome 2 reweights candidate references within each donor and target, then averages targets within that donor and constructs a paired donor interval. The checks use published compact evidence. Full model and source reproduction requires the individual study instructions.

For release verification we compared file contents with the original archives and their inventories, scanned the packages, ran each compact verifier, cleared outputs and executed every notebook on a separate Spark copy, and compared the regenerated plot pixels. Website and protocol checks ran on an isolated copy of the unchanged site using Node 22 and `npm run check`. No website publication or external review status is implied by those checks.
