"""Apply the frozen design-norm and possible single-context repair before scoring."""
import numpy as np
import pandas as pd
from scipy.stats import norm
from common import *
from panel import AXES,equal_levels

def check(d,f):
    p=d[d[f].notna()].copy()
    p["five"],_=equal_levels(p,f,5)
    p["ten"],_=equal_levels(p,f,10)
    t=p[p.five!=3].copy()
    t["side"]=np.where(t.five>3,1,-1)
    t["w"]=t.side/t.groupby(["side","context"]).side.transform("size")/p.context.nunique()
    w=t.groupby("cluster").w.sum()
    width=float(norm.ppf(1-.05/6)*.23*np.sqrt(w.pow(2).sum()))
    counts=p.groupby(["five","context"]).cluster.nunique().unstack(fill_value=0)
    med=p.groupby("five")[f].median()
    checks={"levels":len(med)==5,"clusters":p.groupby("five").cluster.nunique().min()>=15,
            "context":counts.min().min()>=4,"resolution":p[f].nunique()>=10,"spacing":len(med)==5 and med.diff()[1:].min()>=.005-1e-10,
            "precision":width<=.10}
    summary={"eligible":len(p),"clusters":p.cluster.nunique(),"effective_values":p[f].nunique(),
        "width":width,"checks":{k:bool(v) for k,v in checks.items()},"pass":bool(all(checks.values())),
        "values":p.groupby("five")[f].agg(["min","median","max"]).to_dict("records"),
        "cells_by_level":{c:counts[c].to_list() for c in counts},"max_tie":int(p[f].value_counts().max())}
    return p,summary

def build():
    df=pd.read_csv(CACHE/"panel_private.csv");panels=[];gates={}
    for s,d in df.groupby("study"):
        for f in AXES:
            full,summary=check(d,f)
            views=[("full",full,summary)]
            if not summary["pass"] and d.context.nunique()>1:
                views += [(c,*check(t,f)) for c,t in d.groupby("context")]
            candidates=sorted([(name,j["clusters"]) for name,t,j in views if j["pass"]],key=lambda a:-a[1])
            chosen=candidates[0][0] if candidates else None
            for name,t,j in views:
                key=f"{s}_{f}_{name}";j["selected"]=name==chosen
                gates[key]=j
                view=t[["study","context","profile","cluster",f,"five","ten"]].rename(columns={f:"similarity"}).copy()
                view["axis"]=f;view["view"]=name;view["primary"]=j["selected"]
                panels.append(view)
    pd.concat(panels).to_csv(EVIDENCE/"panel_levels.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    save(EVIDENCE/"qualified_panels.json",gates)
    print([(k,v["clusters"],round(v["width"],3)) for k,v in gates.items() if v["selected"]])
if __name__=="__main__":build()
