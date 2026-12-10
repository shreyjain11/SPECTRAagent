"""Compute paired summaries and independent-study checks from retained score rows."""
import argparse
import numpy as np
import pandas as pd
from scipy import sparse
from common import *
from score import load_data, mean_rows, pearson, signed
from amplitude import boot


def overview(s):
    full=pd.read_csv(DATA/f"{s}-condition-scores.tsv.gz",sep="\t")
    output=[]
    for metric,group in full.groupby("metric"):
        tab=group.pivot(index="condition_key",columns="method",values="value")
        x=tab["CellGemma"]-tab["Calibration mean"]
        methods={k:tab[k] for k in tab};methods["CellGemma minus calibration"]=x
        for name,value in methods.items():
            vals=value.dropna()
            q=boot(vals.to_numpy()) if len(vals) else [None,None]
            output.append({"study":s,"metric":metric,"method":name,"n":len(vals),
                        "mean":float(vals.mean()) if len(vals) else None,"interval":q})
    data=pd.read_csv(DATA/f"{s}-level-scores.tsv.gz",sep="\t")
    data=data[(data.n_levels==5)&(data.method=="CellGemma")&(data.analysis=="primary")]
    fam={}; final_family={}
    for ax,g in data.groupby("axis"):
        by=g.pivot(index="condition_key",columns="level",values="value")
        if ax in "RHV":
            v=(by[5]-by[1]).dropna().to_numpy()
            rng=np.random.default_rng(3921)
            dist=v[rng.integers(len(v),size=(12000,len(v)))].mean(1)
        else:
            a=by[1].dropna().to_numpy();b=by[5].dropna().to_numpy()
            rng=np.random.default_rng(221)
            dist=b[rng.integers(len(b),size=(12000,len(b)))].mean(1)-a[rng.integers(len(a),size=(12000,len(a)))].mean(1)
        fam[ax]=np.quantile(dist,[.05/14,1-.05/14]).tolist()
        final_family[ax]=np.quantile(dist,[.05/16,1-.05/16]).tolist()
    tab=pd.read_csv(DATA/f"{s}-S-scores.tsv.gz",sep="\t")
    tab=tab[(tab.n_levels==5)&(tab.method=="CellGemma")&(tab.analysis=="primary")]
    paired=tab.pivot(index="unit_key",columns="level",values="value")
    dif=(paired[5]-paired[1]).to_numpy()
    rng=np.random.default_rng(3921)
    q=np.quantile(dif[rng.integers(len(dif),size=(12000,len(dif)))].mean(1),[.05/16,1-.05/16]).tolist()
    final_family.update({"S":q,"S2":q,"M":json.loads((RESULT/f"{s}-M-decision.json").read_text())["interval"]})
    pp=pd.read_csv(DATA/f"{s}-prediction-receipts-256.tsv",sep="\t")
    summ=dict(profile=output,additional_family_intervals=fam,final_eight_candidate_intervals=final_family,coverage={"cases":len(pp),"eos_before_cap":int(pp.stopped.sum()),
            "median_tokens":float(pp.token_count.median()),"no_valid_update":int((pp.updated_coordinates==0).sum()),
            "median_changed_readouts":float(pp.updated_coordinates.median()),
            "verified_revision":list(pp.revision.unique()),"backend":list(pp.backend.unique())})
    long=DATA/f"{s}-decoded-1024.npz"
    if long.exists():
        p,obs,pr=load_data(s,False); n=sparse.load_npz(long).shape[0]
        v=pr["Calibration mean"][:n]+sparse.load_npz(long).toarray()
        is_target=p["targets"][:n,None]==p["genes"][None,:]
        dim=(~is_target).sum(1)
        acc=lambda z: np.sum((np.abs(z-obs[:n])<=.1)&~is_target,axis=1)/dim
        gain=acc(v)-acc(pr["CellGemma"][:n])
        core=pr["CellGemma"][:n]
        levels=pd.read_csv(DATA/f"{s}-S-prospective.tsv.gz",sep="\t").level.to_numpy()
        curves=[]
        for budget,prediction in [(256,core),(1024,v)]:
            hits=np.abs(prediction-obs[:n])<=.10
            for level in range(1,6):
                use=(~is_target)&(levels==level)
                values=mean_rows(np.where(use,hits,np.nan))
                curves.append({"study":s,"budget":budget,"level":level,"mean":float(values.mean()),"n":n,
                               "lower":boot(values)[0],"upper":boot(values)[1]})
        pd.DataFrame(curves).to_csv(DATA/f"{s}-length-curves.tsv",sep="\t",index=False,float_format="%.9g")
        extra={}
        for name,score in [
            ("Pearson delta",lambda q:pearson(q,obs[:n],~is_target)),
            ("Delta MAE",lambda q:mean_rows(np.where(~is_target,np.abs(q-obs[:n]),np.nan))),
            ("Sign accuracy",lambda q:mean_rows(np.where(~is_target,signed(q,obs[:n]),np.nan))),
        ]:
            delta=score(v)-score(core)
            extra[name]={"short":float(score(core).mean()),"long":float(score(v).mean()),
                         "paired_change":float(delta.mean()),"interval":boot(delta)}
        long_receipts=pd.read_csv(DATA/f"{s}-prediction-receipts-1024.tsv",sep="\t")
        assert long_receipts.key.tolist()==pp.key.iloc[:n].tolist()
        summ["length_sensitivity"]={"cases":n,"fixed_subset":"first 12 by frozen condition hash",
            "mean_accuracy_change":float(gain.mean()),"interval":boot(gain),"budgets":[256,1024],
            "early_stops_at_1024":int(long_receipts.stopped.sum()),"other_metrics":extra,
            "identical_primary_token_prefixes":int((long_receipts.prefix_256_sha256==pp.token_sha256.iloc[:n]).sum()),
            "baseline_recurrence_curve":f"data/{s}-length-curves.tsv"}
    record(RESULT/f"{s}-summary.json",summ)
    return summ


def independence():
    pA,oA,_=load_data("A",False);pB,oB,_=load_data("B",False)
    common,ia,ib=np.intersect1d(pA["genes"],pB["genes"],return_indices=True)
    def center(a):
        a=a-a.mean(1)[:,None]
        return a/np.linalg.norm(a,axis=1)[:,None]
    cross=center(oA[:,ia])@center(oB[:,ib]).T
    # Outcomes are used here only for a cross-study duplicate check after scoring.
    same=pA["targets"][:,None]==pB["targets"][None,:]
    record(PROV/"independence.json",{
        "development":"Replogle 2022, K562 day-8 genome-wide screen","replication":"Arc 2025, H1 embryonic stem cells",
        "independent_measurement_lineage":True,"same_donor_or_cell_line":False,
        "shared_condition_identities":int(same.sum()),"shared_measured_readouts_for_check":len(common),
        "all_cross_dataset_condition_pairs":int(cross.size),"pearson_over_0.99":int((cross>.99).sum()),
        "maximum_observed_cross_dataset_profile_correlation":float(cross.max()),
        "maximum_for_matching_condition_identities":float(cross[same].max()),
        "scope":"independently collected cells and measured responses conditional on a substantially shared finite perturbation library",
        "selection":"H1 chosen before K562 outcome assessment; see frozen/chronology.jsonl and frozen/confirmation.json"})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("study",choices=["A","B","both"]);s=p.parse_args().study
    if s=="both":
        summaries=[overview(key) for key in ("A","B")]
        records=[]
        for study_summary in summaries:
            for item in study_summary["profile"]:
                row={k:v for k,v in item.items() if k!="interval"}
                row.update(lower=item["interval"][0],upper=item["interval"][1],interval_coverage=1-.05/6,
                           resampling_unit="perturbation",source="new audit calculation")
                records.append(row)
        pd.DataFrame(records).to_csv(RESULT/"profile-metrics.tsv",sep="\t",index=False,float_format="%.9g")
        independence()
    else:overview(s)
