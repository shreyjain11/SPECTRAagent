"""Recompute both same-identity features and all frozen level assignments from source values."""
import itertools
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from common import *

def run():
    ma,mb=[read(CACHE/s/"preprocessed/meta.json") for s in ["A","B"]]
    bgenes=set(mb["genes"])
    genes=[g for g in ma["genes"] if g in bgenes]
    ids={g:i for i,g in enumerate(genes)}
    pos={}
    for s,m in [("A",ma),("B",mb)]:
        lookup={g:i for i,g in enumerate(m["genes"])};pos[s]=[lookup[g] for g in genes]
    data=pd.read_csv(CACHE/"panel_private.csv",keep_default_na=False)
    public=pd.read_csv(EVIDENCE/"prospective_panel.csv.gz").set_index("profile")
    mapping=pd.read_csv(EVIDENCE/"source_map.csv.gz",keep_default_na=False).set_index("profile")
    basals={}
    for s,m in [("A",ma),("B",mb)]:
        path=CACHE/s/"preprocessed"
        ctrl=np.load(path/"ctrl_means.npy")
        for cx,j in m["context_to_id"].items():
            basals[s,cx]=rankdata(ctrl[j,pos[s]],method="average")/len(genes)
    tr=CACHE/"A/preprocessed"; lf=np.load(tr/"lfc_true.npy",mmap_mode="r")
    te=np.load(tr/"tested.npy",mmap_mode="r"); cid=np.load(tr/"ctx_ids.npy")
    ctxbyid={v:k for k,v in ma["context_to_id"].items()}
    agreements={};n_ag=0;n_ba=0
    for q in data.itertuples():
        src=mapping.at[q.profile,"sources"];readout=ids.get(q.gene)
        rowidx=tuple(map(int,str(src).split(","))) if str(src) else ()
        agreement=np.nan
        if len(rowidx)>1:
            if rowidx not in agreements:
                rows=lf[np.ix_(rowidx,pos["A"])];rows[~te[np.ix_(rowidx,pos["A"])]]=np.nan
                if readout is not None:rows[:,readout]=np.nan
                sims=[]
                for x,y in itertools.combinations(rows,2):
                    ok=np.isfinite(x)&np.isfinite(y)
                    if ok.sum()<200:sims.append(np.nan);continue
                    a,b=rankdata(x[ok]),rankdata(y[ok]);a-=a.mean();b-=b.mean()
                    sims.append(np.sum(a*b)/np.sqrt(np.sum(a*a)*np.sum(b*b)))
                agreements[rowidx]=round(float(np.mean(sims)),3)
            agreement=agreements[rowidx];n_ag+=1
        basal=np.nan
        if readout is not None and rowidx:
            x=basals[q.study,q.context][readout]
            dist=[abs(basals["A",ctxbyid[int(cid[r])]][readout]-x) for r in rowidx]
            basal=round(float(1-min(dist)),3);n_ba+=1
        assert np.isclose(agreement,public.at[q.profile,"agreement"],equal_nan=True)
        assert np.isclose(basal,public.at[q.profile,"basal"],equal_nan=True)
    levels=pd.read_csv(EVIDENCE/"panel_levels.csv.gz")
    for (s,axis,view),d in levels.groupby(["study","axis","view"]):
        assert np.allclose(d.similarity,public.loc[d.profile,axis])
        multiple=d.groupby("cluster").size()
        weights=1/d.cluster.map(multiple)
        freq=weights.groupby(d.similarity).sum().sort_index()
        cumulative=freq.cumsum()
        for n,col in [(5,"five"),(10,"ten")]:
            thresholds=[cumulative.index[int(np.searchsorted(cumulative.to_numpy(),cumulative.iloc[-1]*i/n))] for i in range(1,n)]
            assignment=1+np.sum(d.similarity.to_numpy()[:,None]>np.asarray(thresholds)[None,:],axis=1)
            assert np.array_equal(assignment,d[col].to_numpy()),(s,axis,view,n)
    save(EVIDENCE/"feature_replay.json",{"profiles_examined":len(data),"finite_agreement_uses":n_ag,"finite_basal_uses":n_ba,
        "recomputed_level_rows":len(levels),"mismatches":0,"network_check":"The independent all-reference float64 cosine check is in verify_split.py.",
        "command":"python scripts/verify_features.py"})
    print("Reconstructed all training-agreement and basal values, and all quintile and decile assignments.")
if __name__=="__main__":run()
