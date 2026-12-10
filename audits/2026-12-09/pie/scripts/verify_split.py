"""Independently rejoin the sources actually recorded by the analysis to the checkpoint split."""
from collections import Counter,defaultdict
import itertools
import numpy as np
import pandas as pd
import torch
import yaml
from common import *

def validate():
    model_path=CACHE/"model/k562/best_auprc.ckpt"
    digest=sha(model_path)
    assert digest=="b9d5a0b3943666d892a56e7a9368f7850826b3f1fe6879e63a1a590f8add7d84"
    ck=torch.load(model_path,map_location="cpu",weights_only=False,mmap=True)["pie"]
    cfg=ck["config"]
    assert cfg==yaml.safe_load((CACHE/"model/k562/config.yaml").read_text())
    stats=ck["data_stats"]
    assert stats==read(CACHE/"model/k562/data_stats.json")["stats"]
    rel=cfg["data"]["split_dir"].removeprefix("data/splits/")
    files={k:CACHE/"split"/rel/(k+".json") for k in ["train","val","test"]}
    files["joint"]=CACHE/"split"/"replogle_wdataset/unseen_ctx_pert/k562/test.json"
    assert sha(files["train"])==stats["train_json_sha256"] and cfg["data"]["dataset_weights"] is None
    assert cfg["data"]["preprocessed_dirs"]==["hf://datasets/arcinstitute/pie_replogle_nadig_essential@"+PINS["A"][1]+"/preprocessed"]
    assert all(PINS["source"][1] in u for u in [cfg["data"]["gene_text_dir"],*cfg["data"]["source_dirs"].values()])
    sets={}
    for k,fn in files.items():
        flat=[(key,g) for key,values in read(fn).items() for g in values]
        assert len(flat)==len(set(flat))
        sets[k]=set(flat)
    assert not any(v&w for v,w in itertools.combinations(sets.values(),2))
    catalog={}; catalogs={}
    for study in ["A","B"]:
        loc=CACHE/study/"preprocessed";meta=read(loc/"meta.json")
        cx={v:k for k,v in meta["context_to_id"].items()}; gx={v:k for k,v in meta["pert_to_id"].items()}
        for name in ["ctx_ids.npy","pert_ids.npy","ctrl_means.npy"]:
            assert sha(loc/name)==meta["array_sha256"][name]
        keys=[(meta["dataset"]+"."+cx[int(c)],gx[int(g)]) for c,g in zip(
            np.load(loc/"ctx_ids.npy"),np.load(loc/"pert_ids.npy"),strict=True)]
        assert len(keys)==len(set(keys))
        catalog[study]=keys;catalogs[study]=set(keys)
    assert set.union(*sets.values()).issubset(catalogs["A"]) and all(c!="replogle.k562" for c,g in sets["train"]|sets["val"])
    expected={}
    for i,key in enumerate(catalog["A"]):
        if key in sets["train"]:expected.setdefault(key[1],set()).add(i)
    assert sum(map(len,expected.values()))==len(sets["train"]) and len(expected)>0
    m=read(CACHE/"A/preprocessed/meta.json")
    for name in m["array_sha256"]: assert sha(CACHE/"A/preprocessed"/name)==m["array_sha256"][name]
    payload={"schema":3,"dirs":[{"dataset":m["dataset"],"meta_sha256":sha(CACHE/"A/preprocessed/meta.json")}],
        "train_json_sha256":sha(files["train"]),**cfg["data"]["evidence"],"fdr_threshold":cfg["data"]["fdr_threshold"]}
    key=hashlib.sha256(json.dumps(payload,sort_keys=True,separators=(",",":")).encode()).hexdigest()
    assert key==stats["evidence_key"]
    private=pd.read_csv(CACHE/"panel_private.csv",keep_default_na=False)
    actual=pd.read_csv(EVIDENCE/"source_map.csv.gz",keep_default_na=False)
    assert set(private.profile)==set(actual.profile) and not private.profile.duplicated().any() and not actual.profile.duplicated().any()
    public=pd.read_csv(EVIDENCE/"prospective_panel.csv.gz")
    assert set(public.profile)==set(private.profile)
    actual=actual.set_index("profile")
    sdir=CACHE/"source/string_space"; vect=np.load(sdir/"embeddings.npy").astype("float64");syms=read(sdir/"meta.json")["keys"]
    idx={g:i for i,g in enumerate(syms)};length=np.linalg.norm(vect,axis=1); vect/=np.where(length>0,length,1)[:,None]
    refs=sorted(g for g in expected if g in idx and length[idx[g]]>0)
    ref=vect[[idx[g] for g in refs]]
    mapped={}; metrics={}
    for study,d in private.groupby("study"):
        counter=Counter(); unique={"axis":set(),"baseline":set()}; queries=set()
        for row in d.itertuples():
            q=catalog[study][row.row]
            assert q==(m["dataset"]+"."+row.context if study=="A" else "orion."+row.context,row.gene)
            assert row.profile==row_id(study,row.context,row.gene) and q not in sets["train"]|sets["val"]
            if study=="A":assert q in sets["test"]|sets["joint"]
            src=actual.loc[row.profile]
            assert src.study==study and str(src.sources)==str(row.sources) and str(src.baseline_rows)==str(row.baseline_rows)
            parse=lambda s:{int(v) for v in str(s).split(",") if v}
            orig=parse(src.sources); base=parse(src.baseline_rows)
            assert orig==expected.get(row.gene,set()) and len(orig)==row.n_train
            if row.n_train: assert base==orig and not row.neighbor
            elif row.gene in idx and length[idx[row.gene]]>0:
                if row.gene not in mapped:
                    cosine=np.einsum("ij,j->i",ref,vect[idx[row.gene]])
                    best=int(np.argmax(cosine));mapped[row.gene]=(refs[best],cosine[best])
                nn,v=mapped[row.gene]
                assert row.neighbor==nn and base==expected[nn] and abs(float(row.network)-v)<=.00051
            else:assert not base
            for role,rr in [("axis",orig),("baseline",base)]:
                counter[role+"_training_row_uses"]+=len(rr)
                unique[role].update(rr)
                assert all(catalog["A"][i] in sets["train"] for i in rr)
            queries.add(q)
        assert counter["axis_training_row_uses"]>0 and counter["baseline_training_row_uses"]>0
        metrics[study]={**counter,"unique_axis_response_rows":len(unique["axis"]),
            "unique_baseline_response_rows":len(unique["baseline"]),"unique_query_rows":len(queries),
            "target_response_rows_in_training":len(queries&sets["train"]),"target_response_rows_in_validation":len(queries&sets["val"]),
            "unknown_source_keys":0,"ambiguous_rows":0,"violations":0}
    codebase=f"https://github.com/ArcInstitute/pie/blob/{CODE}/src/pie/"
    save(EVIDENCE/"split_audit.json",{"command":"python scripts/verify_split.py","checkpoint":url("model","k562/best_auprc.ckpt"),
        "checkpoint_sha256":digest,"experiment":cfg["experiment_name"],"checkpoint_data_revisions":cfg["data"]["preprocessed_dirs"],
        "reference_files":{k:{"url":url("split",str(fn.relative_to(CACHE/"split"))),"sha256":sha(fn),"rows":len(sets[k])} for k,fn in files.items()},
        "evidence_key_recomputed":key,"authoritative_config":url("model","k562/config.yaml"),
        "stats":url("model","k562/data_stats.json"),"matched_embedded_config_and_stats":True,
        "label_evidence_dataset":stats["evidence_datasets"],"training_counts":dict(Counter(c for c,g in sets["train"])),
        "loader":[codebase+n for n in ["config.py","data/splits.py","data/datamodule.py","data/evidence.py","data/dataset.py","predict.py"]],
        "scope":"One K562-held-out model. No fine-tuning. Control-only query dirs use the frozen intersection of measured genes. Every model response-evidence source is in train.json. Query controls and pinned knowledge embeddings are deployment inputs. Validation rows supply no evidence or baseline values.",
        "axis_roles":{"agreement":"same-identity train response rows","network":"pinned human STRING vectors; all reference identities resolved to actual training rows",
                      "basal":"target and training unperturbed control means of the same identity; source contexts eligible only through an actual training pair"},
        "baseline_roles":"Same-identity or nearest identity's measured training LFCs. With neither available, the transfer baseline is undefined. Constant DE score gives prevalence.",
        "training_string_reference_identities":len(refs),"row_maps":"source_map.csv.gz maps each anonymous profile to zero-based row indices in the pinned reference matrix; panel.py reproduces all joins.",
        "panels":metrics})
    print("Verified embedded configuration, training digest, evidence key, all donor records and query exclusions")
if __name__=="__main__": validate()
