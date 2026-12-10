"""Evaluate the fixed historical-response comparator before the main PIE curve."""
import argparse
import numpy as np
import pandas as pd
from common import *
from panel import catalog,axes_gene,columns,ranksim

def run(study):
    if study=="B":assert (EVIDENCE/"release_B.json").exists()
    df=pd.read_csv(CACHE/"panel_private.csv",keep_default_na=False)
    source_map=pd.read_csv(EVIDENCE/"source_map.csv.gz",keep_default_na=False).set_index("profile")
    am,_=catalog("A");m,_=catalog(study)
    genes=axes_gene();gi={g:i for i,g in enumerate(genes)}
    srcidx=columns(genes,am);tid=columns(genes,m)
    def arr(s,n):return np.load(CACHE/s/"preprocessed"/(n+".npy"),mmap_mode="r")
    tr,tm=arr("A","lfc_true"),arr("A","tested")
    labels,tested=arr(study,"lfc_true"),arr(study,"tested")
    records=[]
    for q in df[df.study==study].itertuples():
        refs=[int(i) for i in str(source_map.at[q.profile,"baseline_rows"]).split(",") if i]
        corr=np.nan
        if refs:
            response=tr[np.ix_(refs,srcidx)]
            response[~tm[np.ix_(refs,srcidx)]]=np.nan
            proto=np.nansum(response,axis=0)/np.maximum(1,np.isfinite(response).sum(axis=0))
            truth=labels[q.row,tid].copy()
            truth[~tested[q.row,tid]]=np.nan
            if q.gene in gi:truth[gi[q.gene]]=np.nan
            corr=ranksim(proto,truth)
        records.append(dict(profile=q.profile,transfer=corr))
    out=pd.DataFrame(records);out.to_csv(RESULTS/("baseline_"+study+".csv.gz"),index=False,float_format="%.10g",compression={"method":"gzip","mtime":0})
    print(study,len(out),out.transfer.notna().sum(),"eligible fixed-transfer scores")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("study",choices=["A","B"]);run(p.parse_args().study)
