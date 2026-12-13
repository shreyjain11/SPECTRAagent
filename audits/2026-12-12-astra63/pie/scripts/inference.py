"""Original PIE predict_loaded, strict state load, query rows and controls only."""
from common import *
from binding import get_model,query_path,controls_dir,verify,token_index,PieDataModule
from pie.predict import RowSource,predict_loaded
import sys, time, collections
import torch
def guard(panel,model):
    info=read(ev/f'split_audit_{panel}.json')
    assert info['query_hash']==digest(query_path(panel))
    assert info['join_sha256']==digest(ev/f'join_{panel}.json')
    d=model.config.data
    qcfg=d.model_copy(update={'preprocessed_dirs':[str(controls_dir(panel))]})
    dm=PieDataModule(qcfg,None,model.stats,seed=model.config.seed,evidence_source=d)
    dm.setup_stats(rank=0)
    refs=dm.rows_from_query(query_path(panel))
    assert all(r.row==-1 for r in refs)
    assert dm.dirs[0].controls_only
    mapping=read(ev/f'join_{panel}.json')
    assert [(r.context,sid(r.perturbation)) for r in refs]==[(r['line'],r['unit']) for r in mapping]
    query=dm.dirs[0]
    meta=read(dirs[panel]/'meta.json')
    g={k:i for i,k in enumerate(meta['genes'])}
    assert np.array_equal(query.ctrl_means,load(panel,'ctrl_means')[:,[g[x] for x in query.genes]])
    verify([r.perturbation for r in refs])
    coverage=collections.Counter()
    source_map=[]
    for r in refs:
        names={}
        for name,src in dm._lookup._sources.items():
            key=r.context if src.meta.index=='context' else r.perturbation
            resolved=dm._lookup._resolve(name,key)
            row=src.key_to_row.get(resolved)
            if name=='ncbi_text':assert row==token_index(r.perturbation)
            if row is not None:coverage[name]+=1
            names[name]=row
        source_map.append(names)
    assert coverage['context_text']==len(mapping)
    assert dm.gene_query_text().shape[0]==len(query.genes)
    path=ev/f'lookup_{panel}.json'
    if path.exists():assert read(path)==source_map
    else:save(path,source_map)
    return dict(coverage=dict(coverage),source_indices=digest(path),
                ctrl=digest(controls_dir(panel)/'ctrl_means.npy'),query=info['query_hash'],
                train=info['train_sha256'],checkpoint=info['checkpoint'],code=info['source_commit'],
                join=info['join_sha256'],outputs=len(query.genes),stats_evidence=model.stats.evidence_key)
def run(panel,probe=False,batch=8):
    start=time.perf_counter()
    assert (ev/f'frozen_{panel}.json').exists()
    assert read(ev/f'panel_{panel}.json')['agreement']['adequate']
    model,_=get_model()
    record=guard(panel,model)
    path=query_path(panel)
    if probe:
        assert panel=='A'
        path=work/'probe.json'
        save(path,{k:v[:8] for k,v in read(query_path(panel)).items()})
    t=time.perf_counter()
    b,=predict_loaded(model,RowSource('query',path),[controls_dir(panel)],'cuda',batch).blocks
    torch.cuda.synchronize()
    assert all(np.isfinite(a).all() for a in [b.p_de,b.lfc_pred,b.delta_p_pred])
    assert len(b.contexts)==sum(len(v) for v in read(path).values())
    assert list(zip(b.contexts,b.perts))==[(k.split('.')[1],p) for k,v in read(path).items() for p in v]
    assert b.genes==read(controls_dir(panel)/'meta.json')['genes']
    record.update(rows=len(b.perts),peak_gpu_GiB=torch.cuda.max_memory_allocated()/2**30,
        model_seconds=time.perf_counter()-t,total_seconds=time.perf_counter()-start,batch=batch,utc=now(),
        torch=torch.__version__,cuda=torch.version.cuda,mode='query',precision=model.config.trainer.precision)
    if not probe:
        f=work/f'prediction_{panel}.npz'
        np.savez(f,unit=[sid(p) for p in b.perts],line=b.contexts,genes=b.genes,
                 probability=b.p_de,delta=b.delta_p_pred,lfc=b.lfc_pred)
        record['sha256']=digest(f)
    save(ev/('probe.json' if probe else f'inference_{panel}.json'),record)
    print('probe' if probe else panel,record['rows'],round(record['model_seconds'],3),record['peak_gpu_GiB'])
def verify_outputs(panel,info,mapping,genes):
    record=read(ev/f'inference_{panel}.json')
    model,_=get_model()
    for key,v in guard(panel,model).items():assert record[key]==v,key
    f=work/f'prediction_{panel}.npz'
    assert record['sha256']==digest(f)
    y=np.load(f)
    assert list(y['genes'])==genes
    assert list(zip(y['line'],y['unit']))==[(m['line'],m['unit']) for m in mapping]
    assert y['delta'].shape==(len(mapping),len(genes))
    for s in ['delta','probability','lfc']:assert np.isfinite(y[s]).all()
    source=read(dirs['A']/'meta.json')['genes']
    index={g:i for i,g in enumerate(source)}
    I=[index[g] for g in genes]
    test=keys(panel)
    tr=load('A','delta_p')
    base=np.load(work/f'mean_{panel}.npy')
    for i,e in enumerate(mapping):
        expected=tr[e['sources']][:,I].astype(float).mean(0)
        own=test[e['row']][1]
        if own in genes:expected[genes.index(own)]=0
        assert np.array_equal(base[i],expected)
    assert read(ev/f'panel_{panel}.json')['baseline_sha']==digest(work/f'mean_{panel}.npy')
    import pandas as pd
    scored=pd.read_csv(res/f'scores_{panel}.csv',dtype={'unit':str})
    assert list(zip(scored.line,scored.unit))==list(zip(y['line'],y['unit']))
    info.update(output_npz_sha256=digest(f),verified_outputs=len(mapping),
        verified_mean_rows=len(base),scores=digest(res/f'scores_{panel}.csv'),lookup=record['source_indices'])
if __name__=='__main__':run(sys.argv[1],sys.argv[2]=='probe',int(sys.argv[3]))
