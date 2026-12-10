"""Score fixed, observed expression shifts; aggregate uncertainty by perturbation."""
import argparse
import warnings

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata

from common import *

B=12000
ALPHA=.01
GENE_AXES="RHV"
MODELS=["CellGemma","Calibration mean","No change"]


def ci(x,alpha=ALPHA):
    return [float(v) for v in np.nanquantile(x,[alpha/2,1-alpha/2])]


def within_boot(x,seed=4056):
    a=np.asarray(x,dtype=float)
    a=a[np.isfinite(a)]
    if not len(a):
        return [None,None]
    rng=np.random.default_rng(seed)
    return ci(a[rng.integers(len(a),size=(B,len(a)))].mean(axis=1))


def decisions_boot(low,high,paired):
    if paired:
        return within_boot(high-low)
    rng=np.random.default_rng(221)
    lo=low[np.isfinite(low)];hi=high[np.isfinite(high)]
    return ci(hi[rng.integers(len(hi),size=(B,len(hi)))].mean(1)-
              lo[rng.integers(len(lo),size=(B,len(lo)))].mean(1))


def mean_rows(v):
    n=np.isfinite(v).sum(1)
    return np.divide(np.nansum(v,axis=1),n,out=np.full(len(v),np.nan),where=n>0)


def signed(pred,obs):
    return .5*(1+np.sign(pred)*np.sign(obs))


def pearson(x,y,mask):
    xx=np.where(mask,x,np.nan); yy=np.where(mask,y,np.nan)
    xx=xx-mean_rows(xx)[:,None];yy=yy-mean_rows(yy)[:,None]
    denom=np.sqrt(np.nansum(xx**2,axis=1)*np.nansum(yy**2,axis=1))
    return np.divide(np.nansum(xx*yy,axis=1),denom,out=np.full(len(x),np.nan),where=denom>1e-15)


def load_data(study,baseline):
    p=np.load(WORK/f"{study}-panel.npz")
    measured=np.load(WORK/f"{study}-outcomes.npz")
    ti={g:i for i,g in enumerate(measured["keys"])}
    gi={g:i for i,g in enumerate(measured["genes"])}
    obs=measured["expression"][np.ix_([ti[g] for g in p["targets"]],[gi[g] for g in p["genes"]])]-p["control_truth"]
    zero=np.zeros_like(obs)
    base=zero+p["base"]-p["control"]
    pred={"Calibration mean":base,"No change":zero}
    if not baseline:
        arr=sparse.load_npz(DATA/f"{study}-decoded-256.npz").toarray()
        assert arr.shape==obs.shape
        pred={"CellGemma":base+arr,**pred}
    return p,obs,pred


def profile(study,p,obs,pred,mask):
    rows=[]
    for name,x in pred.items():
        measures={"Pearson delta":pearson(x,obs,mask),"Sign accuracy":mean_rows(np.where(mask,signed(x,obs),np.nan)),
                  "Delta MAE":mean_rows(np.where(mask,np.abs(x-obs),np.nan)),
                  "Within 0.10":mean_rows(np.where(mask,np.abs(x-obs)<=.10,np.nan))}
        for metric,values in measures.items():
            for t,val in zip(p["targets"],values):
                rows.append((study,cond_key(t),name,metric,val))
    return pd.DataFrame(rows,columns=["study","condition_key","method","metric","value"])


def gene_levels(p,obs,pred,mask,axis,nlevels):
    x=p[axis];res=.01 if axis in "RH" else .001
    level=levels(x,nlevels,res)
    expr=levels(p["variability"] if axis=="V" else rank01(p["control"]),10,.001)
    valid_bins=[b for b in np.unique(expr) if min(np.sum((level==j)&(expr==b)) for j in [1,nlevels])>=10]
    # Common bins for endpoint standardization. Intermediate levels may have less support.
    rows=[]
    signed_obs=np.sign(obs)
    for model,v in pred.items():
        hit=signed(v,obs)
        for j in range(1,nlevels+1):
            col=level==j
            if not col.any():
                continue
            m=mask[:,col];a=hit[:,col];y=obs[:,col];sgn=signed_obs[:,col]
            regular=mean_rows(np.where(m,a,np.nan))
            sensitivity={"primary":regular}
            if nlevels==5 and model=="CellGemma":
                pos=mean_rows(np.where(m&(sgn>0),a,np.nan));neg=mean_rows(np.where(m&(sgn<0),a,np.nan))
                sensitivity["direction balanced"]=(pos+neg)/2
                sensitivity["absolute shift at least 0.10"]=mean_rows(np.where(m&(np.abs(y)>=.10),a,np.nan))
                by=[mean_rows(np.where(m[:,expr[col]==b],a[:,expr[col]==b],np.nan)) for b in valid_bins if np.any(expr[col]==b)]
                sensitivity["nuisance matched"]=np.nanmean(by,axis=0) if by else np.full(len(m),np.nan)
            for criterion,out in sensitivity.items():
                for t,z in zip(p["targets"],out):
                    rows.append((axis,nlevels,j,model,criterion,cond_key(t),z,int(col.sum())))
    return rows


def partial(p,axis,score):
    a=p[axis]; other=p["E" if axis=="K" else "K"];deg=p["degree"]
    valid=np.isfinite(a)&np.isfinite(other)&np.isfinite(score)
    X=np.column_stack([np.ones(valid.sum()),rankdata(other[valid]),rankdata(deg[valid])])
    def residual(x):
        return x-X@np.linalg.lstsq(X,x,rcond=None)[0]
    return float(np.corrcoef(residual(rankdata(a[valid])),residual(rankdata(score[valid])))[0,1])


def summarize(study,rows,gate,full=None):
    curve=[]; decisions=[]
    scoretab=full.pivot(index="condition_key",columns=["method","metric"],values="value") if full is not None else None
    for (ax,n,method,control),df in rows.groupby(["axis","n_levels","method","analysis"],sort=False):
        vals={}
        for j,grp in df.groupby("level",sort=True):
            vec=grp.value.to_numpy()
            vals[j]=grp.set_index("condition_key").value
            q=within_boot(vec)
            curve.append((study,ax,n,j,method,control,float(np.nanmean(vec)) if np.isfinite(vec).any() else None,
                          q[0],q[1],int(np.isfinite(vec).sum()),int(grp.n_readouts.iloc[0])))
        if not 1 in vals or not n in vals:
            continue
        if method!="CellGemma" or n!=5 or control!="primary":
            continue
        small=ax in GENE_AXES
        lo,hi=vals[1],vals[n]
        if small: hi=hi.reindex(lo.index)
        diff=hi.mean()-lo.mean()
        low,high=decisions_boot(lo.to_numpy(),hi.to_numpy(),small)
        m=.04 if small else .20
        precision=.04 if small else .17
        means=[vals[i].mean() for i in sorted(vals)]
        safeguards={}
        all_m=rows[(rows.axis==ax)&(rows.method==method)]
        if small:
            for criterion in ["direction balanced","absolute shift at least 0.10","nuisance matched"]:
                alt=all_m[(all_m.n_levels==5)&(all_m.analysis==criterion)].groupby("level").value.mean()
                safeguards[criterion]=float(alt.loc[5]-alt.loc[1])
        else:
            panel=np.load(WORK/f"{study}-panel.npz")
            score=scoretab.loc[[cond_key(t) for t in panel["targets"]],("CellGemma","Pearson delta")].to_numpy()
            safeguards["partial rank correlation"]=partial(panel,ax,score)
        for k in [3,8]:
            compact=all_m[(all_m.n_levels==k)&(all_m.analysis=="primary")].groupby("level").value.mean()
            safeguards[f"{k} levels"]=float(compact.loc[k]-compact.loc[1]) if 1 in compact and k in compact else None
        for b in [0,1]:
            def side(v):
                return v[[int(i[:8],16)%2==b for i in v.index]].mean()
            safeguards[f"hash half {b}"]=float(side(hi)-side(lo))
        control_ok=all(y is not None and np.isfinite(y) and y>(.015 if k in ["absolute shift at least 0.10","nuisance matched"] else 0)
                       for k,y in safeguards.items())
        conditions={
            "pre_gate":gate[ax]["passed"],"effect":bool(diff>=m),
            "positive_lower_bound":low>0,"precision":(high-low)/2<=precision,
            "positive_slope":bool(np.polyfit(np.arange(len(means)),means,1)[0]>0),
            "adjacent_reversals":bool(np.min(np.diff(means))>=(-.03 if small else -.08)),
            "controls_and_expansion":bool(control_ok)}
        passed=all(conditions.values())
        if passed: status="supported"
        elif not conditions["pre_gate"]: status="inadequate panel"
        elif high<m and conditions["precision"]:status="meaningful effect not supported"
        elif not conditions["precision"]:status="inconclusive precision"
        else:status="frozen conjunction not supported"
        if not all(v is None or np.isfinite(v) for v in safeguards.values()):
            safeguards={k:(None if v is None or not np.isfinite(v) else v) for k,v in safeguards.items()}
        decisions.append(dict(study=study,axis=ax,difference=float(diff),ci99=[low,high],meaningful=m,
                              conditions=conditions,diagnostics=safeguards,status=status))
    return pd.DataFrame(curve,columns=["study","axis","n_levels","level","method","analysis","mean","lo99","hi99","n_conditions","n_readouts"]),decisions


def evaluate(study,baseline=False):
    if study=="B" and not (ROOT/"frozen"/"confirmation.json").exists():
        raise ValueError("Confirmation closed")
    p,obs,pred=load_data(study,baseline)
    mask=p["targets"][:,None]!=p["genes"][None,:]
    full=profile(study,p,obs,pred,mask)
    data=[]
    for n in [3,5,8]:
        for ax in GENE_AXES:
            data.extend(gene_levels(p,obs,pred,mask,ax,n))
        for ax in ["K","E"]:
            l=levels(p[ax],n,.005 if ax=="K" else .001)
            for model,v in pred.items():
                q=pearson(v,obs,mask)
                for t,lev,val in zip(p["targets"],l,q):
                    if lev:
                        data.append((ax,n,lev,model,"primary",cond_key(t),val,len(p["genes"])))
    rows=pd.DataFrame(data,columns=["axis","n_levels","level","method","analysis","condition_key","value","n_readouts"])
    gate=json.loads((PROV/f"{study}-panel.json").read_text())["gates"]
    curves,decisions=summarize(study,rows,gate,full)
    dst=WORK if baseline else DATA
    for file,frame in [("condition-scores",full),("level-scores",rows),("curves",curves)]:
        frame.to_csv(dst/f"{study}-{file}.tsv.gz",sep="\t",index=False,float_format="%.9g",compression={"method":"gzip","mtime":0})
    if not baseline:
        record(RESULT/f"{study}-decisions.json",decisions)
    return curves


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("study",choices=["A","B"])
    cli.add_argument("--baseline-only",action="store_true")
    args=cli.parse_args()
    evaluate(args.study,args.baseline_only)
