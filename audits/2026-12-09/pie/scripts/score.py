"""Reduce fresh gene-wise predictions and measured outcomes to anonymous profile-level metrics."""
import argparse
from collections import defaultdict
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.stats import spearmanr, rankdata
from sklearn.metrics import average_precision_score
from common import *
from panel import catalog,axes_gene,columns,ranksim

def counts(study,contexts):
    result={}
    for ctx in contexts:
        count_path=CACHE/"cell_counts"/(ctx+".json")
        if study=="B" or count_path.exists():
            receipt=read(EVIDENCE/("cell_count_projection_"+ctx+".json"))
            assert sha(count_path)==receipt["counts_sha256"]
            table=read(count_path)
            result.update({(ctx,g):n for g,n in table.items()})
            continue
        name={"k562":"K562"}.get(ctx,ctx)
        path=CACHE/study/"de"/(name+".parquet")
        # Only sample metadata are read from these optional large DE tables.
        a=pq.ParquetFile(path)
        for b in a.iter_batches(batch_size=262144,columns=["target","target_ncells"]):
            t=b.to_pandas().drop_duplicates()
            for g,n in t.itertuples(index=False,name=None):
                key=(ctx,g)
                if key in result: assert result[key]==n
                result[key]=int(n)
    return result

def load_predictions(stage):
    outs={};axis=None
    for f in sorted(prediction_dir(stage).glob("*.npz")):
        if ".partial." in f.name: continue
        with np.load(f,allow_pickle=False) as d:
            genes=list(d["genes"]);axis=genes if axis is None else axis
            assert genes==axis
            prob,lfc=d["prob"],d["lfc"]
            for i,uid in enumerate(d["profile"]):
                assert uid not in outs
                outs[str(uid)]=(prob[i],lfc[i])
    return axis,outs

def measure(study):
    if study=="B": assert (EVIDENCE/"release_B.json").exists()
    meta,keys=catalog(study); am,_=catalog("A")
    base=CACHE/study/"preprocessed"; src=CACHE/"A/preprocessed"
    df=pd.read_csv(CACHE/"panel_private.csv",keep_default_na=False)
    df=df[df.study==study].set_index("profile",drop=False)
    genes,model=load_predictions(study)
    assert genes==axes_gene() and set(model)==set(df.index)
    gix={g:i for i,g in enumerate(genes)}
    cols=columns(genes,meta); traincols=columns(genes,am)
    raw={k:np.load(base/(k+".npy"),mmap_mode="r") for k in ["tested","lfc_true","fdr"]}
    for name in raw: assert sha(base/(name+".npy"))==meta["array_sha256"][name+".npy"]
    trlfc=np.load(src/"lfc_true.npy",mmap_mode="r"); trtested=np.load(src/"tested.npy",mmap_mode="r")
    cell=counts(study,df.context.unique())
    scored=[]; fingerprints=[]; profiles=[]; short=[]; witnesses=[]
    # Fixed unranked coordinates make raw-output scale and provenance inspectable without a biological target list.
    witness_order=sorted(range(len(genes)),key=lambda i:hashed("pie-coordinate-v1|",genes[i]))
    for uid,record in df.iterrows():
        row=int(record.row);c,g=keys[row]
        assert (c,g)==(record.context,record.gene)
        y=raw["lfc_true"][row,cols]
        tested=raw["tested"][row,cols] & np.isfinite(y)
        all_pos=(raw["fdr"][row,cols]<.05)[tested]
        inc_ap=(average_precision_score(all_pos,model[uid][0][tested]) if all_pos.any() and not all_pos.all() else 0.)
        target_is_de=g in gix and tested[gix[g]] and raw["fdr"][row,cols[gix[g]]]<.05
        if g in gix:tested[gix[g]]=False
        witness=[i for i in witness_order if tested[i]][:4]
        ranks=np.full(len(genes),np.nan)
        ranks[tested]=rankdata(y[tested])/tested.sum()
        for i in witness:
            witnesses.append(dict(profile=uid,coordinate=gene_id(genes[i]),pie_lfc=float(model[uid][1][i]),
                measured_lfc_rank_fraction=ranks[i],measured_value_sha256=hashlib.sha256(np.array(y[i],dtype="<f8").tobytes()).hexdigest(),
                pie_p_de=float(model[uid][0][i]),measured_de=bool(raw["fdr"][row,cols[i]]<.05)))
        sig=raw["fdr"][row,cols][tested]<.05
        yt=y[tested];pr,fit=model[uid];pr=pr[tested];fit=fit[tested]
        assert np.isfinite(pr).all() and np.isfinite(fit).all()
        metric=ranksim(fit,yt)
        high=abs(yt)>=np.quantile(abs(yt),.8) if len(yt) else np.array([],dtype=bool)
        hmetric=ranksim(fit[high],yt[high])
        donor=[int(i) for i in str(record.baseline_rows).split(",") if i]
        trscore=trstrong=trsim=tr_ap=np.nan
        if donor:
            yy=trlfc[np.ix_(donor,traincols)];yy[~trtested[np.ix_(donor,traincols)]]=np.nan
            yy=yy[:,tested]; available=np.isfinite(yy)
            pred=np.nansum(yy,axis=0)/np.maximum(available.sum(axis=0),1)
            trscore=ranksim(yt,pred)
            trstrong=ranksim(yt[high],pred[high])
            if record.n_train: trsim=np.mean([ranksim(yt,v) for v in yy])
            tr_ap=average_precision_score(sig,abs(pred)) if sig.any() and not sig.all() else 0.
        ap=average_precision_score(sig,pr) if sig.any() and not sig.all() else 0.
        prevalence=float(sig.mean()) if len(sig) else np.nan
        scored.append(dict(study=study,context=c,profile=uid,cluster=record.cluster,n_tested=len(yt),n_de=int(sig.sum()),
            ap_including_self=inc_ap,self_only_positive=int(target_is_de and all_pos.sum()==1),n_cells=cell[c,g],spread=float(np.ptp(np.quantile(yt,[.1,.9]))) if len(yt) else np.nan,pie=metric,transfer=trscore,
            pie_strong=hmetric,transfer_strong=trstrong,truth_source_similarity=trsim,pie_ap=ap,
            baseline_abs_lfc_ap=tr_ap,prevalence=prevalence,excess_ap=ap-prevalence))
        # Exact hashes include the original unmodified target and full common readouts.
        raw_y=np.where(raw["tested"][row,cols],y,np.nan).astype("<f4")
        fingerprints.append(hashlib.sha256(raw_y.tobytes()).hexdigest());profiles.append(uid)
        short.append(np.where(np.isfinite(raw_y),raw_y,0.))
    pd.DataFrame(witnesses).to_csv(RESULTS/("coordinate_check_"+study+".csv.gz"),index=False,float_format="%.9g",compression={"method":"gzip","mtime":0})
    out=pd.DataFrame(scored)
    independent=pd.read_csv(RESULTS/("baseline_"+study+".csv.gz")).set_index("profile")
    assert np.allclose(out.transfer,independent.loc[out.profile,"transfer"],atol=1e-9,equal_nan=True)
    out.to_csv(RESULTS/("profiles_"+study+".csv.gz"),index=False,float_format="%.10g",compression={"method":"gzip","mtime":0})
    np.savez_compressed(CACHE/("fingerprints_"+study+".npz"),profile=np.array(profiles),hash=np.array(fingerprints),lfc=np.asarray(short))
    print(study,len(out),"profiles;",int(out.pie.notna().sum()),"estimable")

def parity():
    genes,pred=load_predictions("calibration");am,rows=catalog("A")
    assert genes==am["genes"] and len(pred)==16
    truth=CACHE/"A/preprocessed"; fdr=np.load(truth/"fdr.npy",mmap_mode="r");tes=np.load(truth/"tested.npy",mmap_mode="r"); y=np.load(truth/"lfc_true.npy",mmap_mode="r")
    a=pd.concat([pd.read_csv(CACHE/"model/k562/eval"/s/"granular_best_auprc.csv") for s in ["unseen_ctx","unseen_ctx_pert"]])
    assert ((a.context=="k562") & (a.n_rows==1)).all() and len(set(zip(a.context,a.perturbation)))==1314
    a=a.set_index("perturbation")
    records=[]
    for i,(c,g) in enumerate(rows):
        uid=row_id("A",c,g)
        if uid not in pred: continue
        p,lfc=pred[uid]; mask=tes[i]; de=(fdr[i]<.05)&mask&np.isfinite(y[i])
        ap=average_precision_score(de[mask],p[mask]) if de.any() and not de[mask].all() else 0.
        rho=float(spearmanr(y[i,de],lfc[de]).statistic) if de.sum()>=2 and np.ptp(lfc[de])>0 else np.nan
        records.append(dict(profile=uid,authors_ap=a.at[g,"binary_auprc"],rerun_ap=ap,
            authors_de_spearman=a.at[g,"spearman_lfc"],rerun_de_spearman=rho))
    out=pd.DataFrame(records);assert len(out)==16
    out.to_csv(EVIDENCE/"calibration.csv",index=False)
    delta=abs(out.authors_ap-out.rerun_ap)
    evidence={"n":len(out),"max_absolute_ap_difference":float(delta.max()),"mean_absolute_ap_difference":float(delta.mean()),"bound":.04,
        "pass":bool((delta<=.04).all()),"details":"Native gene universe and authors' per-pair AP convention. Calibration identities are a deterministic development-only subset."}
    save(EVIDENCE/"calibration.json",evidence)
    print(evidence)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",choices=["A","B","calibration"]);s=p.parse_args().stage
    parity() if s=="calibration" else measure(s)
