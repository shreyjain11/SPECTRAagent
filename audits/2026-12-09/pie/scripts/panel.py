"""Construct the outcome-blind panels and their feature-to-training-row lineage."""
from collections import defaultdict
from itertools import combinations
import math
import warnings
import numpy as np
import pandas as pd
from scipy.stats import rankdata, norm, spearmanr
from common import *

AXES = ["agreement", "network", "basal"]

def catalog(study):
    base = CACHE/study/"preprocessed"
    meta = read(base/"meta.json")
    contexts = {v:k for k,v in meta["context_to_id"].items()}
    genes = {v:k for k,v in meta["pert_to_id"].items()}
    rows = [(contexts[int(c)], genes[int(p)]) for c,p in zip(
        np.load(base/"ctx_ids.npy"), np.load(base/"pert_ids.npy"), strict=True)]
    assert len(rows) == len(set(rows)) == meta["num_rows"]
    return meta, rows

def split(name):
    loc = CACHE/"split"/(SPLIT+"/"+name+".json" if name!="joint" else "replogle_wdataset/unseen_ctx_pert/k562/test.json")
    return {(k.split(".",1)[1],p) for k,vs in read(loc).items() for p in vs}

def axes_gene():
    a,b = [catalog(s)[0]["genes"] for s in ["A","B"]]
    bset = set(b)
    return [g for g in a if g in bset]

def columns(genes, meta):
    idx={g:i for i,g in enumerate(meta["genes"])}
    return np.array([idx[g] for g in genes])

def ranksim(a,b):
    keep = np.isfinite(a) & np.isfinite(b)
    if keep.sum() < 200: return np.nan
    x, y = a[keep], b[keep]
    if x.max()==x.min() or y.max()==y.min(): return np.nan
    return float(spearmanr(x,y).statistic)

def equal_levels(frame, feature, n):
    s = frame.loc[frame[feature].notna(),["cluster",feature]].copy()
    s["w"] = 1 / s.groupby("cluster")["cluster"].transform("size")
    weights=s.groupby(feature,sort=True).w.sum()
    cdf=weights.cumsum().to_numpy()
    cuts=weights.index.to_numpy()[np.searchsorted(cdf,np.arange(1,n)*cdf[-1]/n)]
    out=np.where(frame[feature].isna(),0,np.searchsorted(cuts,frame[feature],side="left")+1)
    return out, cuts

def make(initial=False):
    am,ar=catalog("A"); bm,br=catalog("B")
    lookup={key:i for i,key in enumerate(ar)}
    tr,va,te,joint=map(split,["train","val","test","joint"])
    assert not(tr&va or tr&te or tr&joint or va&te or va&joint or te&joint)
    assert {k for k in ar if k[0]=="k562"}==te|joint
    stats=read(CACHE/"model/k562/data_stats.json")["stats"]
    assert stats["train_json_sha256"]==sha(CACHE/"split"/SPLIT/"train.json")
    cfg=__import__("yaml").safe_load((CACHE/"model/k562/config.yaml").read_text())
    assert cfg["experiment_name"]=="replogle_wdataset/k562" and cfg["data"]["split_dir"].endswith(SPLIT)
    assert all(k in lookup for k in tr|va|te|joint) and all(k[0]!="k562" for k in tr|va)
    assert stats["datasets"]==stats["evidence_datasets"]==["replogle"]
    donors=defaultdict(list)
    for key in sorted(tr): donors[key[1]].append(lookup[key])
    genes=axes_gene(); gi={g:i for i,g in enumerate(genes)}
    cols=columns(genes,am)
    src=CACHE/"A/preprocessed"
    lfc=np.load(src/"lfc_true.npy",mmap_mode="r")
    tested=np.load(src/"tested.npy",mmap_mode="r")
    # Only train rows may cross this boundary during panel construction.
    tids=sorted(lookup[k] for k in tr)
    training=np.array(lfc[np.ix_(tids,cols)])
    training[~tested[np.ix_(tids,cols)]]=np.nan
    ix=dict(zip(tids,range(len(tids))))
    for r in tids:
        if ar[r][1] in gi: training[ix[r],gi[ar[r][1]]]=np.nan
    agree={}
    for g,rr in donors.items():
        vals=[ranksim(training[ix[i]],training[ix[j]]) for i,j in combinations(rr,2)]
        agree[g]=np.mean(vals) if vals and np.isfinite(vals).all() else np.nan
    base={}
    for s,m in [("A",am),("B",bm)]:
        ctrl=np.load(CACHE/s/"preprocessed/ctrl_means.npy")[:,columns(genes,m)]
        assert np.isfinite(ctrl).all()
        base.update({(s,c):rankdata(ctrl[ci])/len(genes) for c,ci in m["context_to_id"].items()})

    source=CACHE/"source/string_space"
    skeys=read(source/"meta.json")["keys"]; si={g:i for i,g in enumerate(skeys)}
    emb=np.load(source/"embeddings.npy").astype(np.float32)
    norms=np.linalg.norm(emb,axis=1)
    emb/=np.where(norms>0,norms,1)[:,None]
    usable=lambda g:g in si and norms[si[g]]>0
    refs=sorted(g for g in donors if usable(g))
    refvec=emb[[si[g] for g in refs]]
    aset={p for _,p in te|joint}; bset={p for _,p in br}
    commons=aset&bset
    membership={g:("A" if hashed("pie-study-v1|",g)%2==0 else "B") for g in commons}
    for c,g in br:
        if not initial and c=="hek293t" and g in commons and g in donors: membership[g]="B"
    novel=sorted(g for g in (aset|bset)-set(donors) if usable(g))
    nn={}
    for i in range(0,len(novel),192):
        group=novel[i:i+192]
        cs=np.einsum("ik,jk->ij",emb[[si[g] for g in group]],refvec,optimize=False)
        assert np.isfinite(cs).all() and np.abs(cs).max()<1.0001
        for g,row in zip(group,cs,strict=True):
            j=int(np.argmax(row));nn[g]=(refs[j],float(row[j]))
    records=[]
    for s,rows in [("A",ar),("B",br)]:
        for row,(c,g) in enumerate(rows):
            if s=="A" and c!="k562" or g in membership and membership[g]!=s: continue
            rr=donors.get(g,[])
            nbor,sim=nn.get(g,("",np.nan))
            x=base[s,c][gi[g]] if g in gi else np.nan
            bsim=1-min(abs(x-base["A",ar[i][0]][gi[g]]) for i in rr) if rr and g in gi else np.nan
            records.append(dict(study=s,context=c,gene=g,row=row,cluster=gene_id(g),profile=row_id(s,c,g),
                n_train=len(rr),sources=",".join(str(i) for i in rr),neighbor=nbor,
                baseline_rows=",".join(str(i) for i in (rr or donors.get(nbor,[]))),
                agreement=round(agree.get(g,np.nan),3),network=round(sim,3),basal=round(bsim,3),
                basal_rank=x,shared_catalog=g in commons,stability=hashed("pie-stability|",g)%2))
    allrows=pd.DataFrame(records)
    retained=[]
    for s,d in allrows.groupby("study",sort=True):
        d=d.copy();d['inclusion_probability']=1.
        if s=="B":
            uu=d.loc[d.n_train==0].drop_duplicates("gene").copy()
            uu["stratum"],_=equal_levels(uu,"network",5)
            take={}
            for _,t in uu.groupby("stratum"):
                keys=sorted(t.gene,key=lambda g:hashed("pie-orion-v1|",g))
                for g in keys[:120]:take[g]=min(1.,120/len(keys))
            d=d.loc[(d.n_train>0)|d.gene.isin(take)].copy()
            d["inclusion_probability"]=d.gene.map(take).fillna(1.)
        for f in AXES:
            for n in [5,10]:
                d[f+"_"+str(n)],_=equal_levels(d,f,n)
        retained.append(d)
    panel=pd.concat(retained,ignore_index=True)
    assert not (set(panel.query("study=='A'").gene) & set(panel.query("study=='B'").gene))
    working=CACHE/"initial_replay" if initial else CACHE
    evidence=working if initial else EVIDENCE
    working.mkdir(parents=True,exist_ok=True)
    panel.to_csv(working/"panel_private.csv",index=False)
    public=panel.drop(columns=["gene","neighbor","row","sources","baseline_rows"])
    public.to_csv(evidence/"prospective_panel.csv.gz",index=False,float_format="%.8g",compression={"method":"gzip","mtime":0})
    # Row-level source maps index the public reference matrix, without disclosing a named target list.
    panel[["study","profile","sources","baseline_rows"]].to_csv(evidence/"source_map.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    sizes={}
    for s,raw in [("A",list(te|joint)),("B",br)]:
        p=panel[panel.study==s]
        sizes[s]={"catalog_rows":len(raw),"catalog_identities":len(set(x[1] for x in raw)),
            "post_study_assignment":int((allrows.study==s).sum()),"selected_profiles":len(p),"selected_identities":p.cluster.nunique(),
            "needed_training_coverage":p.n_train.value_counts().sort_index().to_dict()}
    save(evidence/"lineage_and_counts.json",{"panels":sizes,"common_readouts":len(genes),
        "catalog_identity_overlap":len(commons),"catalog_context_identity_overlap":len((te|joint)&set(br)),
        "retained_identity_overlap":0,"string_training_reference_identities":len(refs),
        "training_rows":len(tr),"validation_rows":len(va),"training_contexts":sorted({c for c,g in tr}),
        "A_lineage":"Replogle et al. 2022 K562 essential, original 10x droplet screen. Other A-file contexts supply only checkpoint-authorized training rows.",
        "B_lineage":"Huang et al. 2025 X-Atlas/Orion, new HCT116 and HEK293T FiCS screens. Neither line occurs in the supervised training/evaluation A corpus. Shared target identities were assigned to exactly one study. Common readout genes are paired coordinates, not replicates.",
        "lineage_links":["https://doi.org/10.1016/j.cell.2022.05.013","https://doi.org/10.1101/2025.06.11.659105","https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Orion"]})
    gate(panel,evidence)
    return panel

def gate(panel,evidence=EVIDENCE):
    summary={}; details=[]
    for (s,d) in panel.groupby("study"):
        for f in AXES:
            p=d[d[f].notna()].copy();level=f+"_5"
            groups=p.groupby(level);bins=[]
            for lv,t in groups:
                bins.append({"level":int(lv),"rows":len(t),"clusters":t.cluster.nunique(),"min":t[f].min(),
                    "q25":t[f].quantile(.25),"median":t[f].median(),"q75":t[f].quantile(.75),"max":t[f].max(),
                    "by_context":t.groupby("context").cluster.nunique().to_dict()})
            lo=p[p[level]<=2].cluster.nunique();hi=p[p[level]>=4].cluster.nunique()
            projected=norm.ppf(1-.05/6)*.23*math.sqrt(1/lo+1/hi) if min(lo,hi) else None
            medians=[b["median"] for b in bins];mincontext=min((b["by_context"].get(c,0) for b in bins for c in d.context.unique()),default=0)
            conditions={"five_levels":len(bins)==5,"independent_clusters":all(b["clusters"]>=15 for b in bins),
                "resolution":p[f].nunique()>=10,"separation":len(bins)==5 and min(np.diff(medians))>=.005-1e-9,
                "context_support":mincontext>=4,"projected_precision":projected is not None and projected<=.10}
            summary[s+"_"+f]={"pass":all(conditions.values()),"conditions":{k:bool(v) for k,v in conditions.items()},
                "range":[p[f].min(),p[f].max()],"effective_values":p[f].nunique(),"largest_tie_profiles":int(p[f].value_counts().max()),
                "eligible_profiles":len(p),"eligible_identities":p.cluster.nunique(),"ineligible_profiles":len(d)-len(p),
                "low_clusters":lo,"high_clusters":hi,"projected_half_width":projected,"levels":bins}
    save(evidence/"panel_gates.json",summary)

if __name__=="__main__":
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument("--replay-initial",action="store_true");args=ap.parse_args()
    make(args.replay_initial)
    out=CACHE/"initial_replay" if args.replay_initial else EVIDENCE
    if args.replay_initial:
        prior=read(EVIDENCE/"panel_gates_initial.json")
        replay=read(out/"panel_gates.json")
        for k in prior:
            for field in ["pass","conditions","eligible_profiles","eligible_identities","levels"]:
                assert replay[k][field]==prior[k][field],(k,field)
    for k,v in read(out/"panel_gates.json").items():
        print(k,v["eligible_profiles"],v["eligible_identities"],v["effective_values"],round(v["projected_half_width"],3),v["pass"])
