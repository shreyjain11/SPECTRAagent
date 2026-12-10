"""Study-level diagnostics on source strength and possible cross-study duplicates."""
import argparse
import numpy as np
import pandas as pd
from common import *
from panel import axes_gene,columns,catalog
from analyze import contrast,cast,bounds

def source_adjust(study):
    scores=pd.read_csv(RESULTS/f"profiles_{study}.csv.gz")
    desc=pd.read_csv(CACHE/"panel_private.csv",keep_default_na=False)
    levels=pd.read_csv(EVIDENCE/"panel_levels.csv.gz")
    levels=levels[(levels.study==study)&(levels.axis=="agreement")&levels.primary]
    d=levels.merge(scores,on=["profile","study","context","cluster"]).merge(desc[["profile","sources","n_train","basal_rank","gene"]],on="profile")
    m,_=catalog("A"); genes=axes_gene(); idx=columns(genes,m);gi={g:i for i,g in enumerate(genes)}
    base=CACHE/"A/preprocessed"; lf=np.load(base/"lfc_true.npy",mmap_mode="r");tested=np.load(base/"tested.npy",mmap_mode="r")
    strength={}
    for r in d.itertuples():
        if r.gene in strength:continue
        values=[]
        for i in map(int,r.sources.split(",")):
            x=lf[i,idx].copy();x[~tested[i,idx]]=np.nan
            if r.gene in gi:x[gi[r.gene]]=np.nan
            values.append(np.ptp(np.nanquantile(x,[.1,.9])))
        strength[r.gene]=np.mean(values)
    d=d[d.five!=3].copy();d["high"]=d.five>=4;d["source_strength"]=np.log(.001+d.gene.map(strength))
    d["target_strength"]=np.log(.001+d.spread);d["log_n"]=np.log(d.n_cells)
    d["basal_rank"]=pd.to_numeric(d.basal_rank,errors="coerce");d["no_basal"]=d.basal_rank.isna();d["basal_rank"]=d.basal_rank.fillna(d.basal_rank.median())
    x=pd.concat([d[["high","source_strength","target_strength","log_n","basal_rank","no_basal","n_train"]],pd.get_dummies(d.context,drop_first=True)],axis=1)
    x.insert(0,"intercept",1.); w=1/np.sqrt(d.groupby("context").profile.transform("count").to_numpy())
    coef=np.linalg.lstsq(x.to_numpy(dtype=float)*w[:,None],d.pie.to_numpy()*w,rcond=None)[0]
    # Descriptive interval conditional on the end pools. Keep all records of a resampled identity together.
    identities,row_index=np.unique(d.cluster,return_inverse=True)
    contexts,context_id=np.unique(d.context,return_inverse=True)
    draws=np.random.default_rng(71021).multinomial(len(identities),np.repeat(1/len(identities),len(identities)),size=3999)
    design=x.to_numpy(dtype=float)
    outcome=d.pie.to_numpy()
    both=[]
    for counts in draws:
        copies=counts[row_index]
        totals=np.bincount(context_id,weights=copies,minlength=len(contexts))
        if (totals==0).any():continue
        rescale=np.sqrt(copies/totals[context_id])
        xx=design*rescale[:,None];yy=outcome*rescale
        original=np.delete(xx,x.columns.get_loc("source_strength"),axis=1)
        both.append([np.linalg.lstsq(original,yy,rcond=None)[0][1],np.linalg.lstsq(xx,yy,rcond=None)[0][1]])
    uncertainty=np.asarray(both)
    out={"study":study,"further_adjusted_high_low":coef[1],
       "assay_adjusted_descriptive_95pct":bounds(uncertainty[:,0],.05),
       "further_adjusted_descriptive_95pct":bounds(uncertainty[:,1],.05),
       "uncertainty_method":"3,999 identity-cluster draws from the extreme pools; equal context weights refitted on each draw. Pointwise 95% descriptive intervals.","training_spread_pearson_with_agreement":np.corrcoef(d.source_strength,d.similarity)[0,1],
       "strata":{str(n):{"n_extreme_pool_profiles":len(t),"contrast":contrast(t,"five","pie",2,4)} for n,t in d.groupby("n_train")}}
    save(RESULTS/("diagnostics_"+study+".json"),cast(out))
def duplicates():
    a,b=[np.load(CACHE/("fingerprints_"+s+".npz")) for s in ["A","B"]]
    def normalize(v):
        x=v.astype(np.float32);x-=x.mean(1)[:,None];return x/np.maximum(np.linalg.norm(x,axis=1)[:,None],1e-10)
    x=normalize(a["lfc"]);y=normalize(b["lfc"])
    maximum=-1;count=0
    for i in range(0,len(y),64):
        with np.errstate(all="ignore"):
            v=y[i:i+64] @ x.T
        assert np.isfinite(v).all() and v.max()<1.0001
        maximum=max(maximum,float(v.max()));count+=int((v>.995).sum())
    out={"exact_A_within":len(a["hash"])-len(set(a["hash"])),"exact_B_within":len(b["hash"])-len(set(b["hash"])),
         "exact_between":len(set(a["hash"])&set(b["hash"])),"pairs_checked":len(x)*len(y),
         "maximum_centered_correlation_between":maximum,"near_threshold":.995,"near_between":count,
         "missing_policy":"Untested readouts zero-filled for this duplication diagnostic; SHA uses canonical float32 and NaN for untested."}
    save(EVIDENCE/"numeric_overlap.json",out)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("study",choices=["A","B"]);s=p.parse_args().study;source_adjust(s)
    if s=="B":duplicates()
