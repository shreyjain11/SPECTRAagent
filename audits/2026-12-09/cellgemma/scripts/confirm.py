"""Lock the one independent confirmation after discovery passes its frozen gates."""
import datetime
from common import *


def release():
    dst=ROOT/"frozen"/"confirmation.json"
    if dst.exists():
        raise FileExistsError("The confirmation notice already exists")
    if (WORK/"B-outcomes.npz").exists():
        raise RuntimeError("Independent outcomes already processed")
    def read(p):return json.loads(p.read_text())
    original=read(RESULT/"A-decisions.json")
    strict=read(RESULT/"A-summary.json")["final_eight_candidate_intervals"]
    accepted=[]
    for d in original:
        lo,hi=strict[d["axis"]]
        limit=.04 if d["axis"] in "RHV" else .17
        if d["status"]=="supported" and lo>0 and (hi-lo)/2<=limit:
            accepted.append(d["axis"])
    s2=read(RESULT/"A-S2-decision.json")
    s_lo,s_hi=strict["S2"]
    if s2["status"]=="supported" and s_lo>0 and (s_hi-s_lo)/2<=.06:
        accepted.append("S2")
    # Original S requires eight originally populated levels in B.
    sg=read(PROV/"B-S-panel.json")
    if read(RESULT/"A-S-decision.json")["status"]=="supported" and s_lo>0 and (s_hi-s_lo)/2<=.06 and min(sg["original_octile_counts"].values())>0:
        accepted.append("S")
    m=read(RESULT/"A-M-decision.json")
    if m["status"]=="supported" and read(PROV/"B-M-panel.json")["passed"]:
        accepted.append("M")
    if not accepted:
        raise RuntimeError("No eligible discovery candidate. Keep H1 sealed.")
    b=read(PROV/"B-panel.json")
    assert all(b["gates"][a]["passed"] for a in accepted if a in AXES)
    if "S2" in accepted:assert sg["passed"] and sg["repaired_octiles_pass"]
    binding=read(PROV/"split_audit.json")
    assert binding["panels"]["B"]["violations"]==0
    sources=[ROOT/"frozen"/s for s in ["design.md","amplitude.md","tie_repair.md","secondary.md","dispersion.md"]]
    sig=[PROV/"split_audit.json",PROV/"A-panel.json",PROV/"B-panel.json",PROV/"A-S-panel.json",PROV/"B-S-panel.json",
         DATA/"B-prospective.tsv.gz",DATA/"B-S-prospective.tsv.gz",RESULT/"A-decisions.json",RESULT/"A-S-decision.json",
         RESULT/"A-S2-decision.json",RESULT/"A-summary.json",PROV/"A-output-check.json",RESULT/"A-M-decision.json",
         PROV/"A-M-panel.json",PROV/"B-M-panel.json",DATA/"B-M-prospective.tsv.gz",PROV/"collection-check.json",
         RESULT/"A-secondary.json",PROV/"A-decoder-check.json",PROV/"A-phenotype-replay.json",PROV/"full-checkpoint.json",
         DATA/"A-prediction-receipts-256.tsv",DATA/"A-curves.tsv.gz",DATA/"A-S-curves.tsv",DATA/"A-M-curves.tsv"]
    for optional in (DATA/"A-prediction-receipts-1024.tsv",DATA/"A-length-curves.tsv",PROV/"A-token-check.json"):
        if optional.exists():
            sig.append(optional)
    now=datetime.datetime.now(datetime.timezone.utc).isoformat()
    claims={
        "R":"Higher matched-calibration directional recurrence predicts at least four percentage points greater sign accuracy across readouts.",
        "H":"Higher directional recurrence in the fixed H1 training set predicts at least four percentage points greater sign accuracy across readouts.",
        "V":"Higher H1 training-control expression rank predicts at least four percentage points greater sign accuracy across readouts.",
        "K":"Greater graph-neighborhood similarity to a fixed Arc training target predicts at least 0.20 higher whole-profile Pearson delta across conditions.",
        "E":"Higher untreated expression rank of the affected target predicts at least 0.20 higher whole-profile Pearson delta across conditions.",
        "S":"Higher basal-state recurrence in the matched calibration bank predicts at least ten percentage points greater accuracy within 0.10 log units, with the original eight-level stability rule.",
        "S2":"Higher basal-state recurrence in the matched calibration bank predicts at least ten percentage points greater accuracy within 0.10 log units, with the uniform tie-preserving eight-level sensitivity.",
        "M":"Readouts with more dispersed historical perturbed responses have at least 0.030 log units more mean absolute prediction error than those with less dispersion."}
    discovered={d["axis"]:d for d in original}
    discovered.update({"S":read(RESULT/"A-S-decision.json"),"S2":s2,"M":m})
    nonqualifying={a:d["status"] for a,d in discovered.items() if a not in accepted}
    if nonqualifying.get("S")=="supported" and min(sg["original_octile_counts"].values())==0:
        nonqualifying["S"]="discovery supported, original H1 eight-level gate inadequate"
    doc={"time_utc":now,"independent_panel":"Arc Virtual Cell Challenge 2025, fixed H1 test, full 100 conditions",
         "development":"Replogle day-8 K562; 97 measured held-out conditions","confirmatory_candidates":accepted,
         "confirmatory_claims":{a:{"statement":claims[a],"discovery_effect":discovered[a]["difference"],
                                  "discovery_final_interval":strict[a],"replication_interval_coverage":1-.05/8,
                                  "required_controls":"All original controls and positive, precise final family interval in frozen specification"} for a in accepted},
         "original_nonpassing_attempts":nonqualifying,
         "source_reference_roles":"Fixed Arc training bank, disjoint H1 control roles and checkpoint-specific holdout",
         "preopening_exposure":"public authors' aggregates, B experimental metadata and untreated controls, H1 training responses, prospective features and gate results only",
         "new_model_scoring_in_B":False,"B_perturbed_outcome_access_at_freeze":False,
         "rules":"Exactly the signed plans and pre-outcome repair. All permitted descriptive analyses are displayed once. No additional H1 look for revised hypotheses.",
         "sha256":{str(p.relative_to(ROOT)):filehash(p) for p in sources+sig}}
    record(dst,doc)
    record(WORK/"B-open.json",doc)
    with (ROOT/"frozen"/"chronology.jsonl").open("a") as f:
        f.write(json.dumps({"time_utc":now,"event":"Development locked and confirmation opened","sha256":filehash(dst),"candidates":accepted})+"\n")
    print("Confirmation candidates",accepted)


if __name__=="__main__":release()
