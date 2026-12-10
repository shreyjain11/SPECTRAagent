"""Aggregate the authors' original K562 per-profile AP on its full, self-inclusive native axis."""
import numpy as np
import pandas as pd
from common import *
from panel import catalog,split
from analyze import ClusterDraws,bounds,cast
def run():
    base=CACHE/"model/k562/eval";m,rows=catalog("A");p=pd.read_csv(CACHE/"panel_private.csv")
    p=p[p.study=="A"]
    tables=[]
    for st,sname in [("unseen_ctx","test"),("unseen_ctx_pert","joint")]:
        t=pd.read_csv(base/st/"granular_best_auprc.csv")
        assert set(zip(t.context,t.perturbation))==split(sname) and (t.n_rows==1).all()
        tables.append(t)
    t=pd.concat(tables).rename(columns={"perturbation":"gene"})
    p=p.merge(t,on=["context","gene"],validate="one_to_one");assert len(p)==len(set(p.profile))
    arrays=CACHE/"A/preprocessed";fdr=np.load(arrays/"fdr.npy",mmap_mode="r"); mask=np.load(arrays/"tested.npy",mmap_mode="r");lfc=np.load(arrays/"lfc_true.npy",mmap_mode="r")
    p["null_ap"]=[float(((fdr[i]<.05)&mask[i]&np.isfinite(lfc[i])).sum()/mask[i].sum()) for i in p.row]
    p["excess_ap"]=p.binary_auprc-p.null_ap
    p[["profile","cluster","binary_auprc","null_ap","excess_ap","spearman_lfc"]].to_csv(CACHE/"authors_native_A.csv.gz",index=False,float_format="%.9g",compression={"method":"gzip","mtime":0})
    data=[]
    for axis in ["agreement","network","basal"]:
        z=p[p[axis+"_5"]>0].reset_index(drop=True); sampler=ClusterDraws(z)
        for metric in ["binary_auprc","null_ap","excess_ap"]:
            for g in range(1,6):
                val,noise=sampler.means(z,z[axis+"_5"].to_numpy()==g,metric)
                interval=bounds(noise,.05)
                data.append(dict(axis=axis,level=g,metric=metric,estimate=val,ci_low=interval[0],ci_high=interval[1],n=(z[axis+"_5"]==g).sum()))
    pd.DataFrame(data).to_csv(RESULTS/"authors_native_A_curves.csv",index=False,float_format="%.9g")
    print("Native K562 profiles",len(p),"official mean AP",round(p.binary_auprc.mean(),4),"constant-score AP",round(p.null_ap.mean(),4))
    print(pd.DataFrame(data).query("axis=='agreement' and metric=='excess_ap'")[["level","estimate","n"]].round(3).to_string(index=False))
if __name__=="__main__":run()
