"""Run unmodified PIE forward/readout on the actual frozen checkpoint and control-only queries."""
import argparse,json,os,time
from pathlib import Path
import numpy as np
import pandas as pd
from common import *
from panel import catalog,axes_gene,columns

def run(stage, batch, device, start, stop):
    import torch
    from pie.data.preprocessed import PreprocessedMeta,write_preprocessed
    from pie.predict import load_checkpoint, predict_loaded, RowSource
    study="A" if stage=="calibration" else stage
    if study=="B": assert (EVIDENCE/"release_B.json").is_file()
    df=pd.read_csv(CACHE/"panel_private.csv"); df=df[df.study==study].copy()
    if stage=="calibration":
        df=df.iloc[sorted(range(len(df)),key=lambda i:hashed("pie-calibration|",df.iloc[i].gene))[:16]]
    df=df.sort_values(["context","gene"]).iloc[start:stop]
    target=prediction_dir(stage)
    target.mkdir(parents=True,exist_ok=True)
    suffix=f"{start}-{start+len(df)}"
    outfile=target/(suffix+".npz")
    if outfile.is_file():
        with np.load(outfile) as existing: assert set(existing["profile"])==set(df.profile)
        return
    tic=time.monotonic()
    path=CACHE/"model/k562/best_auprc.ckpt"
    assert sha(path)=="b9d5a0b3943666d892a56e7a9368f7850826b3f1fe6879e63a1a590f8add7d84"
    for name,sub in [("PIE_DATA_ROOT","data"),("PIE_RUNS_ROOT","runs"),("PIE_CACHE_DIR","evidence_cache")]:
        os.environ[name]=str(CACHE/sub)
    ck=load_checkpoint(path)
    stats=ck.stats.model_dump(mode="json")
    assert sha(CACHE/"split"/SPLIT/"train.json")==stats["train_json_sha256"]
    src={k:str(CACHE/("text_"+study) if k=="ncbi_text" else CACHE/"source"/k) for k in ck.config.data.source_dirs}
    original=ck.config.data
    ck.config=ck.config.model_copy(update={"data":original.model_copy(update={"source_dirs":src,
        "gene_text_dir":str(CACHE/"source/gene_text"),"split_dir":str(CACHE/"split"/SPLIT),
        "preprocessed_dirs":[str(CACHE/"A/preprocessed")],"num_workers":0})})
    m,_=catalog(study)
    genes=m["genes"] if stage=="calibration" else axes_gene()
    ctrl=np.load(CACHE/study/"preprocessed/ctrl_means.npy")[:,columns(genes,m)]
    base=m.copy()
    base.update(genes=genes,num_genes=len(genes),controls_only=True,num_rows=0,num_perts=0,pert_to_id={},pert_ensembl={},array_sha256={})
    qdir=target/("control-"+suffix)
    write_preprocessed(qdir,PreprocessedMeta(**base),{"ctrl_means.npy":ctrl},overwrite=True)
    query=target/("query-"+suffix+".json")
    save(query,{m["dataset"]+"."+c:list(t.gene) for c,t in df.groupby("context",sort=True)})
    pred=predict_loaded(ck,RowSource("query",query),[qdir],device,batch)
    block,=pred.blocks
    assert block.genes==genes and len(block.perts)==len(df)
    profiles=[row_id(study,c,g) for c,g in zip(block.contexts,block.perts,strict=True)]
    assert set(profiles)==set(df.profile) and np.isfinite(block.lfc_pred).all() and np.isfinite(block.p_de).all()
    tmp=outfile.with_suffix(".partial.npz")
    np.savez_compressed(tmp,profile=np.array(profiles),genes=np.array(genes),lfc=block.lfc_pred,prob=block.p_de)
    tmp.replace(outfile)
    statsout={"stage":stage,"rows":len(df),"genes":len(genes),"elapsed_seconds":round(time.monotonic()-tic,2),
        "batch_size":batch,"device":device,"torch":str(torch.__version__),"cuda":torch.version.cuda,
        "gpu":torch.cuda.get_device_name(0) if device=="cuda" else None,"artifact":outfile.name,"sha256":sha(outfile),
        "train_sha256":stats["train_json_sha256"],"evidence_key":stats["evidence_key"],"role":"Fresh unmodified PIE model predictions"}
    save(target/("run-"+suffix+".json"),statsout)
    print(json.dumps(statsout),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",choices=["A","B","calibration"]);p.add_argument("--batch",type=int,default=8)
    p.add_argument("--device",default="cuda");p.add_argument("--start",type=int,default=0);p.add_argument("--stop",type=int,default=None)
    a=p.parse_args();run(a.stage,a.batch,a.device,a.start,a.stop)
