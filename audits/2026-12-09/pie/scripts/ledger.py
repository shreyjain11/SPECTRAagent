"""Build the dated candidate and replication ledger from completed frozen tests."""
from common import EVIDENCE, RESULTS, ROOT, read, save
NAMES={"agreement":"Agreement among training responses","network":"Nearest STRING training identity","basal":"Basal expression match"}
FORMULA={
    "agreement":"Mean pairwise rank correlation across the same identity’s available training contexts",
    "network":"Maximum STRING cosine to an actual training identity for identities unseen in training",
    "basal":"One minus the smallest basal-rank difference from an actual same-identity training context"}
def result(v):
    e=v["endpoints"]["pie"];a,b=e["ci"]
    return f"{e['contrast']:.3f} [{a:.3f}, {b:.3f}]"
def build():
    tests={k:v for s in "AB" for k,v in read(RESULTS/f"tests_{s}.json").items()}
    gates=read(EVIDENCE/"qualified_panels.json")
    freeze=read(EVIDENCE/"release_B.json")
    rows=[]
    for axis,title in NAMES.items():
        a=tests[f"A_{axis}_full"]
        for k,b in tests.items():
            if not k.startswith("B_"+axis+"_"):continue
            view=b["view"]
            if not gates[k]["pass"]:
                status="Inadequate replication panel"
                action="The metadata-only repair was executed. Inspect the retained combined and per-context records. A new independent assay with adequately populated levels would be required to extend the scope."
            elif not a["supported"]:
                status="Development effect ruled out" if a["disposition"]=="specified effect ruled out" else "Unsupported in development"
                action="The one-look rule excluded this axis from confirmation. Preserve the independent study’s descriptive estimate. A revised question would need a new plan and unused data."
            elif b["supported"]:
                status="Replicated on the selected panel"
                action="Source, exposure and numerical closure checks passed. Retain the two primary contexts and the frozen between-identity comparison in the reviewed finding."
            else:
                status="Meaningful effect ruled out in replication" if b["disposition"]=="specified effect ruled out" else "Replication did not establish the frozen claim"
                action="Preserve this attempt and its failed criteria. The registered plan precludes shopping for another replication of the same claim."
            rows.append({"axis":axis,"formula":FORMULA[axis],"development":"Replogle K562","replication":"X-Atlas/Orion",
                "view":view,"qualified_for_replication":freeze["frozen_views"].get(axis)==k,"A_profiles":a["n"],"A_identities":a["n_clusters"],
                "B_profiles":b["n"],"B_identities":b["n_clusters"],"A_result":result(a),"B_result":result(b),
                "A_disposition":a["disposition"],"B_disposition":b["disposition"],"status":status,
                "A_failed_checks":[x for x,y in a["checks"].items() if not y],"B_failed_checks":[x for x,y in b["checks"].items() if not y],
                "next_action":action})
    save(EVIDENCE/"axis_ledger.json",{"entries":rows,"interval":"98.333% family-adjusted perturbation-cluster bootstrap",
       "original_failed_panel":"evidence/panel_gates_initial.json","repair":"specs/panel_amendment.md","exposure":"evidence/exposure.md",
       "replication_freeze":"evidence/release_B.json","full_curves":["results/curves_A.csv","results/curves_B.csv"]})
    lines=["# Axis and replication ledger","","Every result below is a new calculation from the same checkpoint. Estimates compare mean profile accuracy in the two highest and two lowest prospective quintiles. Brackets give family-adjusted 98.33% intervals over perturbation identities. Each study used five independently populated similarity levels. The individual HEK293T and combined Orion agreement views were retained after precision screening.","",
        "| Prospective axis | K562 identities | K562 contrast | Orion view and identities | Orion contrast | Disposition |",
        "|---|---:|---:|---|---:|---|"]
    for r in rows:
        view=r["view"].upper() if r["view"]!="full" else "HCT116 + HEK293T"
        lines.append(f"| {NAMES[r['axis']]} | {r['A_identities']} | {r['A_result']} | {view}, {r['B_identities']} | {r['B_result']} | {r['status']} |")
    lines+=["","## Failed criteria and next actions",""]
    for r in rows:
        va=r["view"].upper() if r["view"]!="full" else "HCT116 + HEK293T"
        a=", ".join(x.replace("_"," ") for x in r["A_failed_checks"]) or "all passed"
        b=", ".join(x.replace("_"," ") for x in r["B_failed_checks"]) or "all passed"
        lines.append(f"- **{NAMES[r['axis']]} · {va}.** K562 checks, {a}. Orion checks, {b}. {r['next_action']}")
    lines+=["","## Exposure, repairs and alternative panels","",
        "The original Orion plan failed its sparse-context gate for agreement and basal match. The prospective repair reserved every training-seen identity shared with HEK293T for Orion, then recomputed all assignments and all precision projections. The repaired pooled agreement view still failed its original precision requirement. HCT116 qualified under the predeclared single-context fallback. The H1 catalogue supplied only 32 multiply observed identities before assignment, below the required 75. Its measurements were reserved. [Original panel](evidence/panel_gates_initial.json) · [Repair](specs/panel_amendment.md) · [Qualification](evidence/qualified_panels.json)",
        "",
        "The experiments come from separate studies and share zero retained perturbation identities. Source rows and test scores carry stable identifiers. The frozen B receipt records the selected axes, fixed views, timestamp and hashes before the first Orion response retrieval and forward pass. [Source audit](evidence/split_audit.json) · [Identity and lineage checks](evidence/lineage_and_counts.json) · [Outcome access](evidence/exposure.md) · [Replication receipt](evidence/release_B.json)",
        "",
        "All five- and ten-level curves, the comparator, stability splits, adjusted effects and failed conjunctions can be inspected directly. The self-inclusive DE reanalysis was prompted by the authors’ K562 per-profile results and is exploratory. [K562 curves](results/curves_A.csv) · [Orion curves](results/curves_B.csv) · [K562 tests](results/tests_A.json) · [Orion tests](results/tests_B.json) · [Chronological history](evidence/search_history.tsv) · [Machine-readable ledger](evidence/axis_ledger.json)",
        ""]
    (ROOT/"axis_ledger.md").write_text("\n".join(lines))
if __name__=="__main__":build()
