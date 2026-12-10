"""Frozen curve estimands, cluster uncertainty, nuisance controls and one-look decisions."""
import argparse
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from common import *

def cmean(df,y):
    return float(df.groupby("context")[y].mean().mean())

def contrast(df,level,y,low,high):
    return cmean(df[df[level]>=high],y)-cmean(df[df[level]<=low],y)

class ClusterDraws:
    def __init__(self,d):
        labels,self.idx=np.unique(d.cluster,return_inverse=True)
        self.n=len(labels)
        self.w=np.random.default_rng(71021).multinomial(self.n,np.repeat(1/self.n,self.n),size=3999).astype(np.float32)
        self.context=d.context.to_numpy()
    def means(self,d,indicator,y):
        val=d[y].to_numpy(dtype=float);vals=[];actual=[]
        for ctx in sorted(d.context.unique()):
            mask=indicator & (self.context==ctx) & np.isfinite(val)
            if not mask.any():continue
            nums=np.bincount(self.idx[mask],weights=val[mask],minlength=self.n).astype(np.float32)
            dens=np.bincount(self.idx[mask],minlength=self.n).astype(np.float32)
            den=np.einsum("ij,j->i",self.w,dens,optimize=False)
            num=np.einsum("ij,j->i",self.w,nums,optimize=False)
            assert np.isfinite(den).all() and np.isfinite(num).all() and den.min()>=0
            vals.append(np.divide(num,den,out=np.full(den.shape,np.nan),where=den>0))
            actual.append(float(val[mask].mean()))
        if not vals:return np.nan,np.full(3999,np.nan)
        return float(np.mean(actual)),np.mean(vals,axis=0)
def bounds(a,alpha):
    return [float(x) for x in np.nanquantile(a,[alpha/2,1-alpha/2])] if np.isfinite(a).any() else [np.nan,np.nan]
def cast(x):
    if isinstance(x,dict):return {k:cast(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [cast(v) for v in x]
    if isinstance(x,(bool,np.bool_)):return bool(x)
    if isinstance(x,(float,np.floating)):return float(x) if np.isfinite(x) else None
    if isinstance(x,np.integer):return int(x)
    return x

def adjusted(d):
    z=d[d.five!=3].dropna(subset=["pie","n_cells","spread"]).copy()
    z["high"]=(z.five>=4).astype(float)
    z["missing_basal"]=z.basal_rank.isna().astype(float)
    z["basal_input"]=z.basal_rank.fillna(z.basal_rank.median())
    z["log_cells"]=np.log(z.n_cells)
    z["log_spread"]=np.log(.001+z.spread)
    x=pd.concat([z[["high","n_train","basal_input","missing_basal","log_cells","log_spread"]],pd.get_dummies(z.context,drop_first=True,dtype=float)],axis=1)
    x.insert(0,"constant",1.)
    weights=1/np.sqrt(z.groupby("context").profile.transform("count").to_numpy())
    coef=np.linalg.lstsq(x.to_numpy()*weights[:,None],z.pie.to_numpy()*weights,rcond=None)[0]
    return float(coef[1])

def analyze(s):
    src=pd.read_csv(RESULTS/("profiles_"+s+".csv.gz"))
    pp=pd.read_csv(EVIDENCE/"prospective_panel.csv.gz")
    allrows=src.merge(pp,on=["profile","study","context","cluster"],validate="one_to_one")
    allrows["pie_minus_transfer"]=allrows.pie-allrows.transfer
    lv=pd.read_csv(EVIDENCE/"panel_levels.csv.gz")
    gates=read(EVIDENCE/"qualified_panels.json")
    prespecified=read(EVIDENCE/"release_B.json")["confirm_axes"] if s=="B" else None
    curves=[];tests={};allctx=[]
    for (axis,view),v in lv[lv.study==s].groupby(["axis","view"]):
        d=v[["profile","five","ten","similarity"]].merge(allrows,on="profile",validate="one_to_one")
        d=d.sort_values(["context","profile"]).reset_index(drop=True)
        uid=f"{s}_{axis}_{view}"
        gate=gates[uid]
        sampler=ClusterDraws(d)
        ends={}
        for y in ["pie","transfer","pie_minus_transfer","pie_strong","transfer_strong","truth_source_similarity","pie_ap","baseline_abs_lfc_ap","prevalence","excess_ap","n_cells","spread"]:
            low,ldraw=sampler.means(d,(d.five<=2).to_numpy(),y)
            high,hdraw=sampler.means(d,(d.five>=4).to_numpy(),y)
            ends[y]={"low":low,"high":high,"contrast":high-low,"ci":bounds(hdraw-ldraw,.05/3)}
            if y in ["pie","transfer","truth_source_similarity","pie_ap","prevalence","pie_strong"]:
                for n,key in [(5,"five"),(10,"ten")]:
                    for value,t in d.groupby(key):
                        mask=(d[key]==value).to_numpy()
                        mean,draw=sampler.means(d,mask,y);lo,hi=bounds(draw,.05)
                        curves.append(dict(study=s,axis=axis,view=view,selected=gate["selected"],metric=y,levels=n,level=value,
                            similarity=t.similarity.median(),sim_min=t.similarity.min(),sim_max=t.similarity.max(),
                            estimate=mean,ci_low=lo,ci_high=hi,n_profiles=t[y].notna().sum(),n_clusters=t.loc[t[y].notna(),"cluster"].nunique()))
        vals=np.array([cmean(g,"pie") for _,g in d.groupby("five")])
        signal=ends["pie"];lo,hi=signal["ci"]; effect=signal["contrast"]
        per_ctx={c:contrast(t,"five","pie",2,4) for c,t in d.groupby("context")}
        for c,t in d.groupby("context"):
            for level,g in t.groupby("five"):
                allctx.append(dict(study=s,axis=axis,view=view,context=c,level=level,n=len(g),similarity=g.similarity.median(),
                                   pie=g.pie.mean(),transfer=g.transfer.mean()))
        halves=[contrast(t,"five","pie",2,4) for _,t in d.groupby("stability")]
        ten=contrast(d,"ten","pie",4,7)
        trend=spearmanr(range(1,6),vals).statistic
        coef=adjusted(d)
        tests_ok={"pre_score_panel":gate["pass"],"effect":effect>=.06,"interval_positive":lo>0,"precision":(hi-lo)/2<=.10,
            "ordered_means":trend>=.8-1e-9,"no_large_reversal":bool(min(np.diff(vals))>=-.04),"context_direction":min(per_ctx.values())>0,
            "finer_resolution":ten>0,"stability_halves":min(halves)>0,"assay_adjustment":coef>0,
            "similarity_validation":axis!="agreement" or ends["truth_source_similarity"]["contrast"]>0,
            "calibration":read(EVIDENCE/"calibration.json")["pass"]}
        eligible=gate["selected"] and (s=="A" or axis in prespecified)
        supported=eligible and all(tests_ok.values())
        disposition=("inadequate panel" if not gate["pass"] else
                     "exploratory" if not eligible else
                     ("discovery-supported" if s=="A" else "replication passed") if supported else
                     "specified effect ruled out" if hi<.06 else "original conjunction did not pass")
        tests[uid]=cast({"axis":axis,"view":view,"eligible_for_decision":eligible,"n":len(d),"n_clusters":d.cluster.nunique(),
                         "n_evaluable":int(d.pie.notna().sum()),"endpoints":ends,"trend_rho":trend,
                         "worst_adjacent_change":min(np.diff(vals)),"context_contrasts":per_ctx,"split_half_contrasts":halves,
                         "decile_contrast":ten,"adjusted_contrast":coef,"checks":tests_ok,"supported":supported,"disposition":disposition})
    save(RESULTS/("tests_"+s+".json"),tests)
    pd.DataFrame(curves).to_csv(RESULTS/("curves_"+s+".csv"),index=False,float_format="%.8g")
    pd.DataFrame(allctx).to_csv(RESULTS/("by_context_"+s+".csv"),index=False,float_format="%.8g")
    summ=[]
    for c,d in allrows.groupby("context"):
        for metric in ["pie","transfer","pie_ap","prevalence"]:
            t=d.dropna(subset=[metric]);w=1/t.inclusion_probability
            assert t.cluster.is_unique
            draws=np.random.default_rng(71021).multinomial(len(t),np.repeat(1/len(t),len(t)),size=3999).astype(np.float32)
            num=np.einsum("ij,j->i",draws,(w*t[metric]).to_numpy(),optimize=False)
            den=np.einsum("ij,j->i",draws,w.to_numpy(),optimize=False)
            lo,hi=bounds(num/den,.05)
            summ.append({"study":s,"context":c,"metric":metric,"profiles":len(t),"clusters":t.cluster.nunique(),"weighted_ci_low":lo,"weighted_ci_high":hi,
                         "sample_mean":t[metric].mean(),"sampling_weighted_mean":np.average(t[metric],weights=w)})
    pd.DataFrame(summ).to_csv(RESULTS/("overview_"+s+".csv"),index=False,float_format="%.8g")
    for k,v in tests.items(): print(k,v["disposition"],round(v["endpoints"]["pie"]["contrast"],3),v["endpoints"]["pie"]["ci"])
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("study",choices=["A","B"]);analyze(p.parse_args().study)
