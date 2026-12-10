"""Independently reproduce all primary PIE and historical-transfer scores from the raw inputs."""
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from common import CACHE, EVIDENCE, RESULTS, prediction_dir, read, row_id, save, sha

def corr(x,y):
    ok=np.isfinite(x)&np.isfinite(y)
    if ok.sum()<200:return np.nan
    # Scoring joins float32 predictions and float64 measurements before ranking.
    # Separate ranks need explicit float64 accumulation for the numerical replay.
    a=rankdata(np.asarray(x[ok],dtype=np.float64))
    b=rankdata(np.asarray(y[ok],dtype=np.float64))
    a-=a.mean();b-=b.mean()
    norm=np.sqrt(np.sum(a*a)*np.sum(b*b))
    return np.sum(a*b)/norm if norm else np.nan

def catalog(study):
    d=CACHE/study/"preprocessed";m=read(d/"meta.json")
    ctx={i:c for c,i in m["context_to_id"].items()};pert={i:g for g,i in m["pert_to_id"].items()}
    mapping={row_id(study,ctx[int(c)],pert[int(g)]):(i,pert[int(g)]) for i,(c,g) in enumerate(zip(
        np.load(d/"ctx_ids.npy"),np.load(d/"pert_ids.npy"),strict=True))}
    assert len(mapping)==m["num_rows"]
    return m,mapping

def run():
    a,_=catalog("A");b,_=catalog("B")
    bnames=set(b["genes"]);genes=[g for g in a["genes"] if g in bnames]
    positions={g:j for j,g in enumerate(genes)};assert len(positions)==len(genes)==6498
    actual=read(EVIDENCE/"split_audit.json")
    mapped=pd.read_csv(EVIDENCE/"source_map.csv.gz",dtype=str,keep_default_na=False).set_index("profile")
    tr=CACHE/"A/preprocessed";src=np.load(tr/"lfc_true.npy",mmap_mode="r");smask=np.load(tr/"tested.npy",mmap_mode="r")
    ac={g:i for i,g in enumerate(a["genes"])};tcols=[ac[g] for g in genes]
    report={}
    for s in "AB":
        native,keys=catalog(s);loc=CACHE/s/"preprocessed";ng={g:i for i,g in enumerate(native["genes"])}
        native_cols=[ng[g] for g in genes];truth=np.load(loc/"lfc_true.npy",mmap_mode="r");tested=np.load(loc/"tested.npy",mmap_mode="r")
        reference=pd.read_csv(RESULTS/f"profiles_{s}.csv.gz").set_index("profile")
        planned=set(pd.read_csv(EVIDENCE/"prospective_panel.csv.gz").query("study==@s").profile)
        assert set(reference.index)==planned
        seen=set();max_pie=max_baseline=0.;base_count=0
        batches=sorted(prediction_dir(s).glob("run-*.json"))
        for spec in batches:
            receipt=read(spec);file=spec.parent/receipt["artifact"]
            assert sha(file)==receipt["sha256"]
            assert (receipt["train_sha256"],receipt["evidence_key"])==(actual["reference_files"]["train"]["sha256"],actual["evidence_key_recomputed"])
            with np.load(file) as block:
                assert list(block["genes"])==genes and receipt["rows"]==len(block["profile"])
                scores=block["lfc"]
                for uid,pred in zip(block["profile"],scores,strict=True):
                    assert uid in planned and uid not in seen;seen.add(uid)
                    i,target=keys[str(uid)];mask=tested[i,native_cols].copy()&np.isfinite(truth[i,native_cols])
                    if target in positions:mask[positions[target]]=False
                    y=truth[i,native_cols][mask]
                    obs=reference.loc[uid]
                    value=corr(pred[mask],y)
                    assert mask.sum()==obs.n_tested and np.isfinite(value)==np.isfinite(obs.pie)
                    if np.isfinite(value):max_pie=max(max_pie,abs(value-obs.pie))
                    ids=[int(t) for t in mapped.at[uid,"baseline_rows"].split(",") if t]
                    if ids:
                        sources=src[np.ix_(ids,tcols)][:,mask]
                        keep=smask[np.ix_(ids,tcols)][:,mask] & np.isfinite(sources)
                        average=np.divide(np.where(keep,sources,0).sum(axis=0),np.maximum(1,keep.sum(axis=0)))
                        value=corr(average,y)
                        assert np.isfinite(value)==np.isfinite(obs.transfer)
                        if np.isfinite(value):base_count+=1;max_baseline=max(max_baseline,abs(value-obs.transfer))
                    else:assert not np.isfinite(obs.transfer)
        print(s, "expected and verified",len(planned),len(seen),seen==planned,"largest differences",max_pie,max_baseline,flush=True)
        assert seen==planned and max(max_pie,max_baseline)<1e-8
        report[s]={"verified_prediction_batches":len(batches),"planned_and_verified_profiles":len(seen),
                   "verified_defined_baselines":base_count,"max_abs_primary_difference":float(max_pie),
                   "max_abs_baseline_difference":float(max_baseline)}
    save(EVIDENCE/"score_replay.json",{"panels":report,"coordinate_count":len(genes),"tolerance":1e-8,
         "procedure":"Rejoin anonymized queries to the pinned native context/perturbation arrays. Reconstruct each non-self mask and compute Pearson correlation of separately derived average tied ranks. Independently reconstruct the baseline with the bound row map. Compare every result with the published numerical rows."})
    print("Verified every primary score, baseline, query identity, measured readout count and production batch binding.")
if __name__=="__main__":run()
