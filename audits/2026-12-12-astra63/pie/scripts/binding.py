"""Rebuild the effective train universe from the checkpoint and verify actual contributors."""
from common import *
import sys, yaml, torch, collections
from pie.predict import load_checkpoint
from pie.data.preprocessed import PreprocessedDir, PreprocessedMeta, write_preprocessed
from pie.data.splits import load_split, resolve_split, split_pairs, check_disjoint
from pie.data.evidence import evidence_cache_key, load_or_build_evidence
from pie.data.samplers import BlendedDistributedSampler
from pie.data.datamodule import PieDataModule
from pie.data.dataset import SourceLookup
from pie.sources.contract import read_source
from tokens import verify, token_index

def file_check(stage):
    for entry in read(ev/f'files_{stage}.json'):
        n,k=entry['repo'],entry['file']
        path=assets/Path(k).name if n==models else work/n/k
        assert refs[n]==entry['revision'] and digest(path)==entry['sha256'],k
    for f,h in read(ev/'code.json')['files'].items():
        assert digest(assets/'upstream'/f)==h

def get_model():
    path=assets/'best_auprc.ckpt'
    assert digest(path)=='b9d5a0b3943666d892a56e7a9368f7850826b3f1fe6879e63a1a590f8add7d84'
    raw=torch.load(path,map_location='cpu',weights_only=False,mmap=True)
    assert raw['pie']['config']==yaml.safe_load((assets/'config.yaml').read_text())
    assert raw['pie']['data_stats']==read(assets/'data_stats.json')['stats']
    loaded=load_checkpoint(path)
    c=loaded.config
    assert c.vars=={'fold':'k562'} and c.experiment_name=='replogle_wdataset/k562'
    d=c.data
    assert d.dataset_weights is None
    for val,n,subdir in [(d.preprocessed_dirs[0],datasets['A'],'preprocessed'),(d.gene_text_dir,sources,'gene_text'),
                         (d.split_dir,splits,fold)]+[(v,sources,k) for k,v in d.source_dirs.items()]:
        assert val.lower()==f'hf://datasets/arcinstitute/{n}@{refs[n]}/{subdir}'.lower(),val
    assert len(d.preprocessed_dirs)==1
    assert Path(d.aliases_path).resolve()==(assets/'upstream/src/pie/sources/curated_aliases.yaml').resolve()
    # Only path and loader-worker changes. Paths were verified above.
    loaded.config=c.model_copy(update={'data':d.model_copy(update={'num_workers':0,'split_dir':str(sp),
        'preprocessed_dirs':[str(dirs['A'])],'gene_text_dir':str(work/sources/'gene_text'),
        'source_dirs':{key:str(work/sources/key) for key in d.source_dirs}})})
    return loaded,dict(checkpoint=digest(path),model_revision=refs[models],epoch=raw['epoch'],step=raw['global_step'],
        train_config=digest(assets/'config.yaml'),data_stats=digest(assets/'data_stats.json'),
        source_commit=code,experiment=c.experiment_name,training_dataset=refs[datasets['A']],
        split=f'{splits}@{refs[splits]}/{fold}',source_revision=refs[sources],
        aliases=digest(d.aliases_path),overrides=['verified local paths','num_workers=0 for inference'])

def query_path(panel):return work/f'query_{panel}.json'
def controls_dir(panel):return work/f'controls_{panel}'
def check(panel,final=False):
    file_check('base')
    if panel=='B':file_check('Bmeta')
    model,info=get_model()
    d=model.config.data
    directory=PreprocessedDir.open(dirs['A'])
    assert directory.dataset=='replogle'
    labels=directory.row_keys()
    assert labels==keys('A') and len(set(labels))==len(labels)
    for k,h in directory.meta.array_sha256.items():assert digest(dirs['A']/k)==h
    allsplits={s:load_split(sp/(s+'.json')) for s in ['train','val','test']}
    for setting in ['unseen_ctx_pert','unseen_pert']:
        base=work/splits/'replogle_wdataset'/setting/'k562'
        for s in ['train','val']:assert digest(base/(s+'.json'))==digest(sp/(s+'.json'))
        allsplits[setting]=load_split(base/'test.json')
    check_disjoint(allsplits)
    resolved={s:resolve_split(z,[directory])['replogle'] for s,z in allsplits.items()}
    assert set(np.concatenate(list(resolved.values())))==set(range(len(labels)))
    train=allsplits['train']
    tr=split_pairs(train)
    forbidden=set().union(*(split_pairs(allsplits[k]) for k in allsplits if k!='train'))
    assert {c for n,c,p in tr}=={'rpe1','hepg2','jurkat'}
    assert all(c!='k562' for n,c,p in tr|split_pairs(allsplits['val']))
    trainsha=digest(sp/'train.json')
    assert trainsha==model.stats.train_json_sha256
    assert evidence_cache_key([directory],trainsha,d.evidence,d.fdr_threshold)==model.stats.evidence_key
    # The single group has positive implicit weight. Replay the first complete sampler epoch.
    sample=set()
    for rank in range(2):
        sample.update(BlendedDistributedSampler(np.zeros(len(tr),int),{0:1},2,rank,model.config.seed))
    assert sample==set(range(len(tr))) and info['epoch']>0
    artifact=load_or_build_evidence([directory],train,trainsha,d.evidence,d.fdr_threshold,work/'aux',forbidden)
    assert set(artifact.donor_keys)==tr and artifact.key==model.stats.evidence_key
    tr_rows=collections.defaultdict(list)
    for i in resolved['train']:
        c,g=labels[i]
        tr_rows[g].append(int(i))
    assert tr and sum(map(len,tr_rows.values()))==len(tr)
    m=read(dirs[panel]/'meta.json')
    q=keys(panel)
    assert len(set(q))==len(q)==m['num_rows'] and m['pert_kind']=='gene'
    assert len(set(m['genes']))==len(m['genes'])
    assert m['dataset']==('replogle' if panel=='A' else 'orion')
    for k in ['ctrl_means','ctx_ids','pert_ids']:
        assert digest(dirs[panel]/(k+'.npy'))==m['array_sha256'][k+'.npy']
    ctrl=load(panel,'ctrl_means')
    assert np.isfinite(ctrl).all() and (ctrl>=0).all()
    use=set(resolved['test']) if panel=='A' else {i for i,(ctx,g) in enumerate(q) if len(tr_rows.get(g,[]))>=2}
    if panel=='B':
        assert not set(m['context_to_id']) & set(directory.contexts)
        assert not set(q)&set(labels)
    genes=[g for g in directory.genes if g in set_genes] if (set_genes:=set(m['genes'])) else []
    assert len(genes)>4000
    # Exact published symbols as in PIE. Ensembl mismatch blocks rather than silently recodes.
    both=set(directory.pert_ensembl)&set(m.get('pert_ensembl',{}))
    mismatches=[g for g in both if m['pert_ensembl'][g].split('.')[0]!=directory.pert_ensembl[g].split('.')[0]]
    assert not set(mismatches)&{q[i][1] for i in use}
    tc={g:i for i,g in enumerate(m['genes'])}
    subctrl=ctrl[:,[tc[g] for g in genes]]
    meta=PreprocessedMeta.model_validate(dict(m,genes=genes,num_genes=len(genes),num_rows=0,num_perts=0,
                        pert_to_id={},pert_ensembl={},controls_only=True,array_sha256={}))
    write_preprocessed(controls_dir(panel),meta,{'ctrl_means.npy':subctrl},overwrite=True)
    mapping=[]; query=collections.defaultdict(list)
    for i in sorted(use,key=lambda i:(q[i][0],sid(q[i][1]))):
        c,p=q[i]
        assert c in m['context_to_id'] and (m['dataset'],c,p) not in tr|split_pairs(allsplits['val'])
        hits=tr_rows.get(p,[])
        assert hits
        for j in hits:
            a,b=labels[j]
            assert b==p and ('replogle',a,b) in tr and ('replogle',a,b) not in forbidden
        mapping.append({'unit':sid(p),'line':c,'row':int(i),'sources':hits,'control_row':m['context_to_id'][c]})
        query[m['dataset']+'.'+c].append(str(p))
    assert len({x['unit'] for x in mapping})==len({q[i][1] for i in use}) and mapping
    assert len({(x['line'],x['unit']) for x in mapping})==len(mapping)
    if panel=='A':assert set(query['replogle.k562'])==set(allsplits['test']['replogle.k562'])
    sourcefile=ev/f'join_{panel}.json'
    if sourcefile.exists():assert read(sourcefile)==mapping
    else:save(sourcefile,mapping)
    save(query_path(panel),query)
    qb=set(p for arr in query.values() for p in arr)
    info.update(command=f'python scripts/binding.py {panel}'+(' final' if final else ''),
        train_sha256=trainsha,evidence_key=artifact.key,metadata=digest(dirs[panel]/'meta.json'),
        label_revision=refs[datasets[panel]],split_rows={s:len(v) for s,v in resolved.items()},
        train_contexts={k:len(v) for k,v in train.items()},training_units=len(tr_rows),first_epoch_covered=len(sample),
        validation_contexts={k:len(v) for k,v in allsplits['val'].items()},verified_actual_evidence_donors=len(artifact.donor_keys),
        all_held_out_excluded=len(forbidden),query_hash=digest(query_path(panel)),query_genes=len(genes),
        query_lines={k:len(v) for k,v in query.items()},query_rows=len(mapping),perturbations=len(qb),
        release_rows=len(q),with_0_1_2_3_donors=[sum(len(tr_rows.get(g,[]))==j for c,g in q) for j in range(4)],
        exact_symbols_with_ensembl_check=len(qb&both),conflicts=len(qb&set(mismatches)),
        join_sha256=digest(sourcefile),baseline_and_proxy_links=sum(len(e['sources']) for e in mapping),
        source_rows_by_context=dict(collections.Counter(labels[i][0] for r in mapping for i in r['sources'])),
        shared_with_A=len(qb&set(allsplits['test']['replogle.k562'])),
        unmatched_source_links=sum(('replogle',*labels[j]) not in tr for e in mapping for j in e['sources']),
        heldout_source_links=sum(('replogle',*labels[j]) in forbidden for e in mapping for j in e['sources']),
        ambiguous_source_rows=len(labels)-len(set(labels)),
        roles={'sources':'Train row ordinals for query proxy, baseline and covariates. See join and loader.',
               'control_row':'Public unperturbed query context mean, allowed at prediction',
               'row':'Release metadata ordinal and later measured endpoint only',
               'knowledge':'Pinned external lookup sources, no new response access'})
    if final:
        from inference import verify_outputs
        verify_outputs(panel,info,mapping,genes)
    save(ev/('split_audit_'+panel+('_final' if final else '')+'.json'),info)
    print(panel, info['query_lines'],info['query_genes'],len(qb),info['baseline_and_proxy_links'],info['with_0_1_2_3_donors'])
    return info
if __name__=='__main__':check(sys.argv[1],len(sys.argv)>2 and sys.argv[2]=='final')
