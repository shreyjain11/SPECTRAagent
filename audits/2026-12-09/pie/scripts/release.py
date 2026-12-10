"""Bind the reserved one-look replication to A's decisions, validated inputs and measured precision."""
from datetime import datetime, timezone
from common import *

def release():
    tests=read(RESULTS/"tests_A.json")
    gates=read(EVIDENCE/"qualified_panels.json")
    sc=read(EVIDENCE/"split_audit.json")
    assert not sc["panels"]["B"]["violations"] and read(EVIDENCE/"calibration.json")["pass"]
    donor=read(EVIDENCE/"model_input_audit.json");eq=read(EVIDENCE/"training_label_equivalence.json")
    assert donor["actual_donors_missing_from_train"]==0 and eq["above_tolerance"]==eq["finite_mask_disagreements"]==0
    assert read(EVIDENCE/"feature_replay.json")["mismatches"]==0
    actual=read(EVIDENCE/"accelerator_donors.json") if (EVIDENCE/"accelerator_donors.json").is_file() else None
    if actual is not None:
        assert actual["evidence_key"]==sc["evidence_key_recomputed"] and actual["nontraining_donors"]==actual["missing_training_donors"]==0
    eligible=[v["axis"] for v in tests.values() if v["supported"]]
    b={v["axis"]:k for v in tests.values() for k,g in gates.items()
       if k.startswith("B_"+v["axis"]+"_") and g["selected"] and g["pass"] and v["axis"] in eligible}
    assert b, "No supported A axis with a qualified reserved B panel. Return to discovery."
    out=EVIDENCE/"release_B.json"
    inputs=["specs/design.md","specs/panel_amendment.md","specs/scoring_details.md","specs/diagnostics.md","specs/replication.md",
            "results/tests_A.json","results/curves_A.csv","evidence/split_audit.json","evidence/qualified_panels.json",
            "evidence/panel_levels.csv.gz","evidence/prospective_panel.csv.gz","evidence/calibration.json","evidence/model_input_audit.json",
            "evidence/training_label_equivalence.json","evidence/feature_replay.json","evidence/range_transport.json"]
    if actual is not None:inputs.extend(["evidence/accelerator_donors.json","evidence/source_identity_gpu.json"])
    record={"confirm_axes":sorted(b),"frozen_views":b,"timestamp_utc":datetime.now(timezone.utc).isoformat(),
        "frozen_artifact_sha256":{p:sha(ROOT/p) for p in inputs},
        "dataset":"X-Atlas/Orion; previously accessed only catalog, gene axes and untreated controls. Original Orion experiments belong to neither K562 development nor PIE training.",
        "decision":"One release, the same fixed checkpoint, primary endpoint, controls, effect >= 0.06, positive lower bound and interval half-width <= 0.10. All three hypotheses share a fixed Bonferroni family. Score other comparisons only as exploratory. Never search alternative replications for an adequate non-replication."}
    if out.exists():
        old=read(out);assert old["frozen_artifact_sha256"]==record["frozen_artifact_sha256"]
        assert old["confirm_axes"]==record["confirm_axes"];return
    save(out,record);print("Released B once:",sorted(b))
if __name__=="__main__":release()
