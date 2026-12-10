"""Write the independent decision record from completed A tests before the single release."""
from pathlib import Path
import json,datetime
from common import ROOT
root=ROOT
assert not (root/"evidence/release_B.json").exists()
test=json.load(open(root/"results/tests_A.json"))
panels=json.load(open(root/"evidence/qualified_panels.json"))
lines=["# Independent replication freeze","",f"Recorded {datetime.datetime.now(datetime.timezone.utc).isoformat()} before the first Orion outcome access or forward pass. The published cross-dataset model-card summary was known during scouting. It concerns a different checkpoint. The primary K562 discovery and Orion replication use exactly the same K562-held-out weights.","","## Development decisions","","| Frozen axis | K562 identities | High minus low, 98.33% interval | Original decision | Orion confirmatory view |","|---|---:|---|---|---|"]
for k,v in test.items():
    s=v["endpoints"]["pie"];ax=v["axis"]
    qualified=[key.removeprefix(f"B_{ax}_") for key,z in panels.items() if key.startswith(f"B_{ax}_") and z["pass"] and z["selected"]]
    view=", ".join(qualified) if v["supported"] else "Exploratory only"
    lines.append(f"| {ax} | {v['n_clusters']} | {s['contrast']:.4f} [{s['ci'][0]:.4f}, {s['ci'][1]:.4f}] | {v['disposition']} | {view} |")
lines+=["","## What counts as replication","",
"Test the same between-identity prediction of signed log₂ fold-change ranks at 6,498 common human readouts, omitting the targeted readout, untested and nonfinite measurements. A profile needs at least 200 retained genes and nonconstant ranks. The fixed baseline uses the historical LFC mean or the preassigned nearest training identity as specified for each axis. The input mapping permits untreated target-context expression and the exact frozen model’s original knowledge and training sources. All affected donor and comparator rows have been matched to the checkpoint’s 2,603 actual training profiles. [Original hypotheses and contract](design.md) · [Independent source join](../evidence/split_audit.json)",
"",
"Orion is the independent 2025 Huang et al. HCT116/HEK293T study. The two experiments, cell lines and retained identity sets are disjoint from K562. The panel was assigned and sampled using metadata before the K562 model scores. Every eligible multiply seen HCT116 identity is retained after cross-study allocation. The original two-line agreement test and the HEK293T-only view missed the precision gate. HCT116 qualified with 254 identities, 179 distinct agreement values at 0.001 resolution and 48–54 independent identities per quintile. This choice was recorded before either study’s score curves. [Amended panel rule](panel_amendment.md) · [All prospective gates](../evidence/qualified_panels.json) · [Numerical range checks](../evidence/range_transport.json)",
"",
"Only an axis meeting its complete K562 conjunction in the table qualifies for a confirmatory look. Compare the higher two to the lower two prospective quintiles. Weight contexts equally and bootstrap complete perturbation identities 3,999 times. Retain the original three-axis family for 98.333% intervals, a minimum difference of 0.06 Spearman units, a positive lower bound and a maximum half-width of 0.10. Require ordered quintile means, bounded reversals, positive direction in each included context, the fixed hash halves, the decile contrast and the assay-adjusted estimate. The agreement axis also requires increasing realized source-to-test correlation. The thresholds, nuisance controls, exclusions and rules governing missingness appear in the original specification. The source-strength diagnostic describes a stronger conditional comparison. [Scoring details](scoring_details.md) · [Source strength](diagnostics.md)",
"",
"Each prequalified view receives one confirmatory look. An adjusted upper bound below 0.06 rules out the specified useful effect in the tested population. Failure of any other mandatory condition leaves the original conjunction unsupported. Invalid source, precision, lineage or overlap checks withhold acceptance. All other Orion curves, including views that failed the panel gate and any axis that failed in K562, remain descriptive. The independent study cannot be reused to confirm an outcome-informed change. [K562 decisions and controls](../results/tests_A.json) · [K562 five- and ten-level curves](../results/curves_A.csv)",""]
(root/"specs/replication.md").write_text("\n".join(lines))
