"""Check every model-input key against original source tables and inspect the built evidence cache."""
from collections import Counter
import numpy as np
import pandas as pd
import yaml
from common import *
from panel import axes_gene,split
def check():
    cp=read(EVIDENCE/"split_audit.json");key=cp["evidence_key_recomputed"]
    base=CACHE/"evidence_cache/evidence"/key
    upstream=read(base/"response_meta.json")
    assert upstream["cache_key"]==key and upstream["n_rows_accumulated"]==2603
    observed=[]
    for p in base.glob("context_response/*/shard_meta.json"):
        shard=read(p);assert shard["dataset"]=="replogle" and shard["train_json_sha256"]==cp["reference_files"]["train"]["sha256"]
        observed.extend(tuple(q) for q in shard["donor_keys"])
    assert len(observed)==len(set(observed)) and set(observed)==split("train")
    panel=pd.read_csv(CACHE/"panel_private.csv")
    alias=yaml.safe_load((Path(os.environ["PIE_CODE"])/"src/pie/sources/curated_aliases.yaml").read_text())
    counts={}
    for study,dd in panel.groupby("study"):
        counts[study]={}
        for s in SOURCES:
            src=read(CACHE/"source"/s/"meta.json")
            direct=set(src["keys"]); table=alias.get(s,{})
            query=axes_gene() if s=="gene_text" else dd["context" if s=="context_text" else "gene"].to_list()
            roles=Counter(); used=set()
            for q in query:
                if q in direct:roles["direct"]+=1;used.add(q)
                elif table.get(q) in direct: roles["alias"]+=1;used.add(table[q])
                else:roles["missing"]+=1
            if s=="ncbi_text":
                trimmed=read(CACHE/("text_"+study)/"meta.json")
                assert used==set(trimmed["keys"])
                assert sha(CACHE/("text_"+study)/"embeddings.npy")==read(EVIDENCE/("tokens_"+study+".json"))["subset_sha256"]
            if s=="gene_text":assert not roles["missing"]
            counts[study][s]={"role":"fixed external knowledge input","lookup_uses":len(query),"unique_keys_used":len(used),**roles}
    save(EVIDENCE/"model_input_audit.json",{"model_evidence_cache_key":key,"actual_donor_records":len(observed),
        "actual_donors_missing_from_train":0,"train_records_missing_from_actual_donors":0,
        "validation_in_actual_donors":len(split("val")&set(observed)),"query_K562_in_actual_donors":sum(c=="k562" for c,g in observed),
        "upstream_evidence_rule":upstream["rules"],"knowledge_input_coverage":counts,
        "unperturbed_input":"One control vector per query cell context. Exact common-gene order and bytes determined by the pinned native control arrays.",
        "command":"PIE_CODE=/path/to/pinned/checkout python scripts/input_coverage.py (after the first forward pass builds the evidence cache)"})
    print("Exact match to every donor in the built PIE evidence cache; input coverage verified.")
if __name__=="__main__":check()
