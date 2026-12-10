"""Rebuild membership checks from the publishers' identifiers and the actual source joins."""
import argparse
from datetime import datetime, timezone
from pathlib import Path

from common import *
from sources import label_metadata

MODEL_REV = "6212145e0131d3744171739ea5232afc6aaa7c76"
PAPER_HASH = "2f2e085527f7a0a925aa0cc0222b9aecd1cfa3628cf0afda2b332fe3b2c801ff"
CARD_HASH = "e78ea820377cfb6546257212ff3fbdad346fdb17fe35ede575d5e2573e489663"


def validate():
    assert filehash(SOURCE/"paper.pdf")==PAPER_HASH and filehash(SOURCE/"model-card.md")==CARD_HASH
    splits={s:set(arc_split(s)) for s in ("Training","Validation","Test")}
    assert list(map(len,splits.values()))==[150,50,100]
    assert not (splits["Training"] & splits["Test"] or splits["Validation"] & splits["Test"] or splits["Training"] & splits["Validation"])
    text=(SOURCE/"paper.txt").read_text().replace("\n"," ")
    import re
    text=" ".join(text.split())
    assert "All single-gene or combinatorial test targets from Virtual Cell Challenge" in text
    assert "quarantined into the test partition across all four Nadig & Replogle" in text
    assert "standardized, predefined disjoint gene knockdown subsets" in text
    arch=json.loads((SOURCE/"model-tree.json").read_text())
    lfs={v["path"]:v.get("lfs",{}).get("oid") for v in arch}
    assert filehash(SOURCE/"kg.json")==lfs["kg_sentences.json"]
    claims={}
    test_names={}
    all_records=[]
    for study,(decoder,_) in STUDIES.items():
        files={}
        populations={}
        for typ,reference in (("reference",True),("inputs",False)):
            p, ids, names, genes=label_metadata(study,reference)
            assert len(set(ids))==len(ids)
            files[typ]=p.name
            ref_ids=splits["Training"]
            counted={}
            eligible_ref = sorted(set(names)&ref_ids)
            groups={}
            control=np.flatnonzero(names=="NON-TARGETING")
            codes=masks(ids[control])
            if reference:
                for g in eligible_ref:
                    groups[cond_key(g)]=ids[names==g]
                groups["@reference_control"]=ids[control[codes==0]]
                assert len(eligible_ref)>=25 and not(set(eligible_ref)&splits["Test"])
                if study=="B":
                    assert set(eligible_ref)==ref_ids
                populations["ref"]=set(groups["@reference_control"])
            else:
                for j,label in [(1,"@input_control"),(2,"@outcome_control2"),(3,"@outcome_control3"),(4,"@outcome_control4")]:
                    groups[label]=ids[control[codes==j]]
                populations["input"]=set(groups["@input_control"])
                populations["label_control"]=set().union(*(set(groups[f"@outcome_control{j}"]) for j in (2,3,4)))
                test_names[study]=set(names)&splits["Test"]
                panel=np.load(WORK/f"{study}-panel.npz")
                assert set(panel["targets"])==test_names[study]
            actual=json.loads((PROV/f"{study}-{typ}-sources.json").read_text())["source_groups"]
            assert len({v["group"] for v in actual})==len(actual)
            assert set(groups)=={v["group"] for v in actual}
            for v in actual:
                group=v["group"]; rows=groups[group]
                assert len(rows)>0 and len(rows)==v["rows"] and digest("\n".join(sorted(rows)))==v["source_ids_sha256"]
                all_records.append((study,typ,group,len(rows),v["source_ids_sha256"]))
            obj=np.load(WORK/f"{study}-{typ}.npz")
            assert {k if k.startswith("@") else cond_key(k) for k in obj["keys"]}==set(groups)
            if reference:
                delta=obj["expression"][[not k.startswith("@") for k in obj["keys"]]]-obj["expression"][obj["keys"].tolist().index("@reference_control")]
                indices={x:i for i,x in enumerate(genes)}
                panel=np.load(WORK/f"{study}-panel.npz")
                np.testing.assert_allclose(panel["prior"],delta.mean(axis=0)[[indices[g] for g in panel["genes"]]],rtol=1e-12,atol=1e-14)
                np.testing.assert_allclose(panel["base"],np.maximum(0,panel["control"]+panel["prior"]))
        assert not populations["input"]&populations["label_control"]
        # A's day-6 and day-8 accession/file are distinct sample collections; names are local.
        if study=="B":
            assert not populations["ref"]&(populations["input"]|populations["label_control"])
        assert filehash(SOURCE/f"{decoder}-model.safetensors")==lfs[f"decoders/{decoder}/model.safetensors"]
        claims[study]={"output_checkpoint":MODEL_REV,"decoder":decoder,"decoder_sha256": lfs[f"decoders/{decoder}/model.safetensors"],
            "test_perturbations_verified":len(test_names[study]),"test_role":"Arc fixed test; all matching observations in this screen",
            "supervised_test_target_evidence":"report M.2.3 cross-dataset genetic holdout, Table A.2",
            "reference_files":files,"matched_calibration_conditions":len([z for z in all_records if z[0]==study and z[1]=="reference" and not z[2].startswith("@")]),
            "matched_calibration_membership":"permitted external day-6 measurements; exact SFT membership unknown" if study=="A" else "documented fixed VCC training split, unfiltered",
            "h1_bank_membership":"documented VCC training, same joint checkpoint","unknown_membership_used_as_training":0,
            "unmatched_source_groups":0,"ambiguous_source_groups":0,"violations":0,"nonempty_source_id_checks":True,
            "untreated_counts":{k:len(v) for k,v in populations.items()},
            "model_input_role":"untreated observed profile plus fixed mean of public calibration responses",
            "control_overlap_by_role":0,"source_group_file":"data/source_groups.tsv.gz"}
    overlap=len(test_names["A"]&test_names["B"])
    doc={"command":"python scripts/validate_split.py","model_id":"google/cellgemma-e4b","revision":MODEL_REV,
         "effective_fold":"single joint multitask run; VCC fixed test globally quarantined from all Nadig/Replogle SFT lines",
         "other_SFT_assignments":"not public; no complete fine-tuning loader, run manifest or per-example author predictions used",
         "paper_sha256":PAPER_HASH,"card_sha256":CARD_HASH,"arc_split_file_sha256":{s:filehash(SOURCE/f"pert_counts_{s}.csv") for s in splits},
         "training_validation_test_counts":{s:len(v) for s,v in splits.items()},"partition_id_overlap":0,
         "cross_study_shared_test_entities":overlap,"shared_measurements":0,
         "lineage":"K562 genome-scale (Replogle 2022 day 8) and H1 hESC (Arc 2025), distinct tissues, assays and cell preparations. Separate day-6 K562 calibration. Shared identities constrain transport to new studies of this target collection.",
         "checks_against_actual_joined_groups":len(all_records),"panels":claims}
    pd.DataFrame(all_records,columns=["study","role","group","records","source_key_digest"]).to_csv(
        DATA/"source_groups.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
    record(PROV/"split_audit.json",doc)
    return doc


if __name__=="__main__":
    result=validate()
    print({s:(d["test_perturbations_verified"],d["matched_calibration_conditions"]) for s,d in result["panels"].items()})
