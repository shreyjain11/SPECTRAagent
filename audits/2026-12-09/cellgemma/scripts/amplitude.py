"""Frozen basal-state recurrence and fixed-tolerance shift accuracy analysis."""
import argparse
import json

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from common import *
from sources import label_metadata
from score import load_data, mean_rows, within_boot, ci

TAIL=.05/6
BOOT=12000


def boot(v):
    a=np.asarray(v); idx=np.random.default_rng(3921).integers(len(a),size=(BOOT,len(a)))
    return ci(a[idx].mean(1),TAIL)


def constrained_octiles(x):
    values, inv, cnt = np.unique(np.rint(x / .01), return_inverse=True, return_counts=True)
    cum=np.r_[0,np.cumsum(cnt)]; size=len(values); n=len(x)
    cost=np.full((9,size+1),np.inf); prev=np.full(cost.shape,-1,dtype=int);cost[0,0]=0
    for k in range(1,9):
        for end in range(k,size+1):
            choices=np.flatnonzero((cum[end]-cum[:end]>=100)&np.isfinite(cost[k-1,:end]))
            if len(choices):
                best=choices[np.argmin(cost[k-1,choices])]
                cost[k,end]=cost[k-1,best]+(cum[end]-k*n/8)**2
                prev[k,end]=best
    if not np.isfinite(cost[8,size]):
        raise ValueError("Eight tie-preserving groups cannot meet the frozen minimum")
    end=size; labels=np.empty(size,int)
    for k in range(8,0,-1):
        start=prev[k,end];labels[start:end]=k;end=start
    return labels[inv]


def prospective(study):
    p=np.load(WORK/f"{study}-panel.npz")
    bank=np.load(WORK/f"{study}-reference.npz")
    keys=bank["keys"].tolist();idx={g:i for i,g in enumerate(bank["genes"])}
    grid=bank["expression"][:,[idx[g] for g in p["genes"]]]
    delta=grid[[not s.startswith("@") for s in keys]]-grid[keys.index("@reference_control")]
    x=(np.abs(delta)<=.10).mean(0); level=levels(x,5,.01)
    octiles=constrained_octiles(x)
    df=pd.DataFrame({"octile_repair":octiles,"readout_key":[readout_key(g) for g in p["genes"]],"similarity":x,"level":level})
    df.to_csv(DATA/f"{study}-S-prospective.tsv.gz",sep="\t",index=False,float_format="%.9g",compression={"method":"gzip","mtime":0})
    dist=[]
    for l in range(1,6):
        v=x[level==l]
        dist.append({"level":l,"units":len(v),"min":float(v.min()) if len(v) else None,
                     "median":float(np.median(v)) if len(v) else None,"max":float(v.max()) if len(v) else None})
    support=[d["units"] for d in dist]
    unique,count=np.unique(np.round(x,2),return_counts=True)
    half=2.64*.17/np.sqrt(len(p["targets"]))
    gate={"levels":dist,"distinct_values":len(unique),"ties":int(count[count>1].sum()),"reference_conditions":len(delta),
          "conditions":len(p["targets"]),"prospective_half_width":float(half),
          "passed":bool(len(unique)>=10 and min(support)>=100 and len(p["targets"])>=75 and half<=.06 and
                        all(dist[i]["median"]<dist[i+1]["median"] for i in range(4)))}
    groups={str(int(j)):int((levels(x,8,.01)==j).sum()) for j in range(1,9)}
    medians=[float(np.median(x[octiles==j])) for j in range(1,9)]
    gate["original_octile_counts"]=groups
    gate["repaired_octile_counts"]=[int((octiles==j).sum()) for j in range(1,9)]
    gate["repaired_octile_medians"]=medians
    gate["repaired_octiles_pass"]=bool(np.min(np.diff(medians))>0 and min(gate["repaired_octile_counts"])>=100)
    record(PROV/f"{study}-S-panel.json",gate)
    return x


def placebo(study):
    p=np.load(WORK/f"{study}-panel.npz")
    path,ids,names,genes=label_metadata(study,False)
    idx={g:i for i,g in enumerate(genes)}; cols=[idx[g] for g in p["genes"]]
    nrows=np.flatnonzero(names=="NON-TARGETING")
    use=nrows[masks(ids[nrows])==4]; depth=STUDIES[study][1]
    _,_,symbols,_=label_metadata(study,False)
    control=np.mean(p["controls"][[1,2]],axis=0)
    individual=[]
    with h5py.File(path) as h:
        if study=="A":
            individual=normalized(h["X"][use],depth)[:,cols]
            group_size=1
        else:
            group_size=int(np.median([np.sum(symbols==t) for t in p["targets"]]))
            batches=len(use)//group_size
            order=np.random.default_rng(3904).permutation(use)[:batches*group_size]
            assigned=np.full(len(names),-1)
            assigned[order]=np.repeat(np.arange(batches),group_size)
            sums=np.zeros((batches,len(genes)))
            ptr=h["X/indptr"][:]; data=h["X/data"];indices=h["X/indices"]
            for i in sorted(order):
                segment=slice(int(ptr[i]),int(ptr[i+1]))
                np.add.at(sums[assigned[i]],indices[segment], data[segment])
            individual=normalized(sums,depth)[:,cols]
    np.savez_compressed(WORK/f"{study}-placebo.npz",shifts=individual-control,group_size=group_size)


def score(study,baseline=False):
    p,obs,pred=load_data(study,baseline)
    x=pd.read_csv(DATA/f"{study}-S-prospective.tsv.gz",sep="\t").similarity.to_numpy()
    gate=json.loads((PROV/f"{study}-S-panel.json").read_text())
    mask=p["targets"][:,None]!=p["genes"][None,:]
    expr=levels(rank01(p["control"]),5,.001)
    var=levels(rank01(p["variability"]),3,.001)
    strata=expr*10+var
    placebo=np.load(WORK/f"{study}-placebo.npz")
    z=placebo["shifts"]
    ref=np.load(WORK/f"{study}-reference.npz")
    idx={g:i for i,g in enumerate(ref["genes"])}
    idx=[idx[g] for g in p["genes"]]
    refkeys=ref["keys"].tolist()
    rd=ref["expression"][:,idx]-ref["expression"][refkeys.index("@reference_control"),idx]
    scale=np.median(np.abs(rd[[not k.startswith("@") for k in refkeys]]),axis=0)+.03
    rows=[]
    for n,rule in [(3,"midrank"),(5,"midrank"),(8,"midrank"),(8,"constrained")]:
        lev=constrained_octiles(x) if rule=="constrained" else levels(x,n,.01)
        size=n
        common=[b for b in np.unique(strata) if min(np.sum((strata==b)&(lev==j)) for j in (1,size))>=5]
        for j in range(1,size+1):
            incl=lev==j
            if not incl.any():continue
            for model,v in pred.items():
                err=np.abs(v[:,incl]-obs[:,incl]);ok=mask[:,incl]
                hit=err<=.1
                measures={"primary":mean_rows(np.where(ok,hit,np.nan))}
                if n==5 and model=="CellGemma":
                    measures["tolerance 0.20"]=mean_rows(np.where(ok,err<=.20,np.nan))
                    measures["high basal expression"]=mean_rows(np.where(ok&(rank01(p["control"])[incl]>=.5),hit,np.nan))
                    by=[mean_rows(np.where(ok[:,strata[incl]==b],hit[:,strata[incl]==b],np.nan))
                        for b in common if np.any(strata[incl]==b)]
                    measures["expression and noise matched"]=np.mean(by,axis=0) if by else np.full(len(ok),np.nan)
                    measures["mean absolute error"]=mean_rows(np.where(ok,err,np.nan))
                    measures["scaled absolute error"]=mean_rows(np.where(ok,err/scale[incl],np.nan))
                for test,vals in measures.items():
                    rows.extend((study,n,rule,j,model,test,cond_key(t),float(y),int(incl.sum())) for t,y in zip(p["targets"],vals))
            if n==5:
                rows.extend((study,n,rule,j,"Untreated placebo","primary",f"placebo-{k+1:03d}",float(y),int(incl.sum()))
                            for k,y in enumerate((np.abs(z[:,incl])<=.1).mean(1)))
    tab=pd.DataFrame(rows,columns=["study","n_levels","level_rule","level","method","analysis","unit_key","value","n_readouts"])
    dest=WORK if baseline else DATA
    tab.to_csv(dest/f"{study}-S-scores.tsv.gz",sep="\t",index=False,float_format="%.9g",compression={"method":"gzip","mtime":0})
    curve=[]
    for k,g in tab.groupby(["study","n_levels","level_rule","level","method","analysis"],sort=False):
        vals=g.value.to_numpy(); vals=vals[np.isfinite(vals)]
        ci_bounds=boot(vals) if len(vals) else [None,None]
        curve.append((*k,float(vals.mean()) if len(vals) else None,*ci_bounds,len(vals),g.n_readouts.iloc[0]))
    curve=pd.DataFrame(curve,columns=["study","n_levels","level_rule","level","method","analysis","mean","lo","hi","n_units","n_readouts"])
    curve.to_csv(dest/f"{study}-S-curves.tsv",sep="\t",index=False,float_format="%.9g")
    if baseline:return
    def end(n,method="CellGemma",analysis="primary",rule="midrank"):
        d=tab[(tab.n_levels==n)&(tab.level_rule==rule)&(tab.method==method)&(tab.analysis==analysis)].pivot(index="unit_key",columns="level",values="value")
        last=n
        if last not in d or 1 not in d:return pd.Series(dtype=float)
        return d[last]-d[1]
    primary=end(5);gap=float(primary.mean()); bounds=boot(primary)
    placebo_dif=end(5,"Untreated placebo").to_numpy()
    placebo_gap=float(placebo_dif.mean())
    generator=np.random.default_rng(37781)
    model_dif=primary.to_numpy()
    model_boot=model_dif[generator.integers(len(model_dif),size=(BOOT,len(model_dif)))].mean(1)
    placebo_boot=placebo_dif[generator.integers(len(placebo_dif),size=(BOOT,len(placebo_dif)))].mean(1)
    gap_above_placebo_interval=ci(model_boot-placebo_boot,.05/8)
    lev5=levels(x,5,.01)
    common5=[b for b in np.unique(strata) if all(np.sum((lev5==j)&(strata==b))>=5 for j in [1,5])]
    controls={k:float(end(5,analysis=k).mean()) for k in ["tolerance 0.20","high basal expression","expression and noise matched",
                                                               "mean absolute error","scaled absolute error"]}
    controls.update({f"{n} levels":(float(end(n).mean()) if len(end(n)) else None) for n in [3,8]})
    for half in (0,1):
        controls[f"hash half {half}"]=float(primary[[int(s[:8],16)%2==half for s in primary.index]].mean())
    primary_curve=curve[(curve.n_levels==5)&(curve.method=="CellGemma")&(curve.analysis=="primary")].sort_values("level")
    passes={"prospective_panel":gate["passed"],"meaningful":gap>=.1,"precision":(bounds[1]-bounds[0])/2<=.06,"positive_interval":bounds[0]>0,
            "ordered":bool(np.min(np.diff(primary_curve["mean"]))>=-.04),
            "matched":controls["expression and noise matched"]>=.04,"high_expression":controls["high basal expression"]>0,
            "stability":all(controls[k] is not None and controls[k]>0 for k in ["3 levels","8 levels","hash half 0","hash half 1","tolerance 0.20"]),
            "above_placebo":gap-placebo_gap>.02}
    status="supported" if all(passes.values()) else "frozen conjunction not supported"
    if controls["8 levels"] is None: status="inadequate original eight-level check"
    original=dict(study=study,axis="S",status=status,difference=gap,interval=bounds,
        conditions=passes,diagnostics=controls,placebo_gap=placebo_gap,placebo_units=len(z),placebo_group_size=int(placebo["group_size"]),
        excess_over_placebo=gap-placebo_gap,excess_placebo_diagnostic_99_375_interval=gap_above_placebo_interval,
        baseline_endpoint_gaps={name:float(end(5,name).mean()) for name in ["Calibration mean","No change"]},
        matched_coverage="common input-expression quintile by control-variability tertile strata",
        common_strata=len(common5),matched_endpoint_readouts=[int(np.sum((lev5==j)&np.isin(strata,common5))) for j in [1,5]])
    record(RESULT/f"{study}-S-decision.json",original)
    repaired=original.copy()
    plan=passes.copy()
    plan["stability"]=all(controls[k]>0 for k in ["3 levels","hash half 0","hash half 1","tolerance 0.20"]) and float(end(8,rule="constrained").mean())>0
    plan["prospective_eight_level_gate"]=gate["repaired_octiles_pass"]
    v=primary.to_numpy()
    rng=np.random.default_rng(3921)
    draws=v[rng.integers(len(v),size=(BOOT,len(v)))].mean(1)
    stricter=ci(draws,.05/7)
    plan["seven_family_interval"]=stricter[0]>0 and (stricter[1]-stricter[0])/2<=.06
    repaired.update(axis="S2",interval=stricter,conditions=plan,status="supported" if all(plan.values()) else "frozen conjunction not supported",
                    diagnostics={**controls,"eight tie-preserving levels":float(end(8,rule="constrained").mean())})
    record(RESULT/f"{study}-S2-decision.json",repaired)
    

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("study",choices=["A","B"])
    p.add_argument("step",choices=["panel","placebo","baseline","score"]);a=p.parse_args()
    if a.step=="panel":prospective(a.study)
    elif a.step=="placebo":placebo(a.study)
    else:score(a.study,a.step=="baseline")
