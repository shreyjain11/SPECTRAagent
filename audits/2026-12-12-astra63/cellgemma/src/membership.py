"""Build source joins and validate actual contributing keys against original files.

No X reads here. Re-execute with 'check' to compare to actual used indices and
batch receipts. IDs in the compact tables can be reconstructed by digest().
"""
from sources import *
from collections import Counter
import csv
import numpy as np
import pandas as pd
import h5py

def digest(s):return hashlib.sha256(s.encode()).hexdigest()
def short(s):return digest(s)[:16]
def arrayhash(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def wordhash(words):return digest('\n'.join(str(w) for w in words))
def config(k):
    assert k in ['A','B']
    return ('vcc',52343) if k=='A' else ('k562',12142)
def decode(h):
    if isinstance(h,h5py.Group):
        v=decode(h["categories"])
        c=h["codes"][:]
        assert c.min()>=0
        return v[c]
    return h.asstr()[:] if h.dtype.kind in 'OSU' else h[:].astype('str')
def metadata(f):
    path=W/(f+'.h5ad')
    assert path.stat().st_size==load(E/(f+'_file.json'))['bytes']
    with h5py.File(path,'r') as h:
        v=h['var']
        features=decode(v[v.attrs['_index']])
        o=h['obs']
        s=pd.DataFrame({'target':decode(o['perturbation' if f=='B' else 'target_gene']),
                        'batch':decode(o['batch']),'id':decode(o[o.attrs['_index']])})
        s['target']=s.target.str.upper()
        shape=h['X'].shape if f=='B' else h['X'].attrs['shape']
        assert tuple(shape)==(len(s),len(features))
    assert s.id.is_unique and s.notna().all().all()
    return s,np.array([g.upper() for g in features])
def assignments():
    parts={}
    for p in ['test','train','validation']:
        f=W/(p+'.csv')
        assert sha(f)==load(E/'release.json')['documents'][p]['sha256']
        df=pd.read_csv(f)
        assert len(df)==dict(test=100,train=150,validation=50)[p]
        parts[p]=dict(zip(df.target_gene.str.upper(),map(int,df.n_cells)))
    assert len(set().union(*parts.values()))==300
    return parts
def authors():
    rel=load(E/'release.json')
    assert rel['revision']==REV and sha(W/'card')==rel['files']['README.md']['sha256']
    assert sha(W/'report.pdf')==rel['documents']['report']['sha256']
    p=subprocess.check_output(['pdftotext','-layout',W/'report.pdf','-'],text=True)
    p=' '.join(p.split())
    for clause in ['single multi-task CellGemma','quarantined into the test partition across all four',
                   'strictly on its respective training partition','training-derived priors','predefined disjoint gene knockdown',
                   'https://huggingface.co/google/cellgemma-e4b']:
        assert clause in p,clause
    import re
    exceptions=re.search(r'Three gene symbols \(([^)]+)\) present in the fixed public Virtual Cell Challenge',p)
    assert exceptions
    excluded=set(exceptions.group(1).split(', '))
    assert len(excluded)==3
    return excluded
def split_ids(s,salt,n):
    # Random-hash order within each batch, then round-robin. Rotate small strata.
    ix=np.empty(len(s),dtype=int)
    for label,group in s.groupby('batch',sort=True).indices.items():
        items=s.iloc[group].id
        order=np.argsort([short(salt+i) for i in items])
        ix[group[order]]=(np.arange(len(group))+int(short(salt+str(label)),16)%n)%n
    return ix
def eligible(k):
    exc=authors()
    src=assignments()
    dec,_=config(k)
    kg=load(asset('kg_sentences.json'))
    mu=load(asset('decoders/'+dec+'/mean_delta_global.json'))
    rel=load(E/'release.json')
    for f in ['kg_sentences.json',*[f'decoders/{dec}/'+ff for ff in ['mean_delta_global.json','config.json','model.safetensors']]]:
        assert sha(asset(f))==rel['files'][f]['sha256']
    assert len(set(x.upper() for x in mu))==len(mu)
    q,genes=metadata(k)
    c='CONTROL' if k=='B' else 'NON-TARGETING'
    h,hgenes=metadata('H') if k=='A' else (q,genes)
    assert np.array_equal(genes,hgenes)
    if k=='A':
        assert q[q.target!=c].target.value_counts().to_dict()==src['test']
        assert h[h.target!=c].target.value_counts().to_dict()==src['train']
        assert set(q.id)&set(h.id)==set(q.loc[q.target==c,'id'])==set(h.loc[h.target==c,'id'])
        assert set(zip(q.loc[q.target==c,'id'],q.loc[q.target==c,'batch']))==set(zip(h.loc[h.target==c,'id'],h.loc[h.target==c,'batch']))
    tcount=q.target.value_counts().to_dict()
    hcount=h.target.value_counts().to_dict()
    conditions=sorted([g for g in src['test'] if tcount.get(g,0)>=9 and g not in exc and g in kg and kg[g].split()[0]==g],key=short)
    history=sorted([g for g in src['train'] if hcount.get(g,0)>=9],key=short)
    assert len(set(conditions+history))==len(conditions)+len(history) and len(conditions)>0 and len(history)>0
    # Public metadata projections are the complete allow-lists. Nothing else joins.
    assert not set(history)&(src['test'].keys()|src['validation'].keys())
    assert len({short(i) for i in conditions+history})==len(conditions)+len(history)
    ctrl=h[h.target==c].copy()
    ctrl['pool']=split_ids(ctrl,'control-v1',5)
    assert set(ctrl.pool)==set(range(5))
    roles={}
    hg=h.groupby('target',sort=False).indices
    tg=q.groupby('target',sort=False).indices
    for j,g in enumerate(history):
        roles['h:'+g]=hg[g]
    for j in range(5):roles[f'c:{j}']=ctrl.index[ctrl.pool==j].to_numpy()
    for g in conditions:
        group=q.iloc[tg[g]]
        z=split_ids(group,'half-v1',2)
        for j in range(2):
            x=group.index[z==j].to_numpy()
            assert len(x)>0
            roles[f't{j}:'+g]=x
    counts=Counter(genes)
    allowed=kg.keys() & {g.upper() for g in mu}
    cols=np.array([i for i,g in enumerate(genes) if counts[g]==1 and g in allowed])
    assert len(set(genes[cols]))==len(cols)>1000
    return locals_subset(k,conditions,history,cols,genes,roles,q,h,src,exc,ctrl,c)
def locals_subset(k,conditions,history,cols,genes,roles,q,h,src,exc,ctrl,c):
    return dict(k=k,test=conditions,history=history,cols=cols,all_genes=genes,genes=genes[cols],roles=roles,
                q=q,h=h,src=src,exc=exc,ctrl=ctrl,c=c)
def rolefile(k,name):return 'H' if k=='A' and not name.startswith('t') else k
def phase_names(p,phase):
    return [a for a in p['roles'] if (a.startswith('t') or a in ('c:3','c:4'))==(phase=='truth')]
def role_id(r):
    prefix,g=r.split(':')
    return r if prefix=='c' else prefix+':'+short(g)
def source_join(p,check=False):
    k=p['k']
    stats=[]
    for phase in ['reference','truth']:
        prefix=W/f'{k}_{phase}'
        if check:
            used=np.load(str(prefix)+'_used.npz')
            assert set(used.files)=={role_id(x) for x in phase_names(p,phase)}|{'columns'}
            assert np.array_equal(used['columns'],p['cols'])
        for name in phase_names(p,phase):
            role=role_id(name)
            f=rolefile(k,name)
            df=p['h'] if f=='H' else p['q']
            ii=used[role] if check else p['roles'][name]
            assert np.array_equal(ii,p['roles'][name]) and len(ii)>0
            ss=df.iloc[ii]
            key=name.split(':')[1]
            if role.startswith('h'):
                assert (ss.target==key).all() and key in p['src']['train'] and key not in p['src']['test']
                typ='public_reference'
            elif role.startswith('t'):
                assert (ss.target==key).all() and key in p['src']['test'] and key not in p['exc']
                typ='test_response'
            else:
                assert (ss.target==p['c']).all() and (p['ctrl'].loc[ii,'pool']==int(key)).all()
                typ=['reference_controls','reference_controls','prompt_controls','truth_controls','truth_controls'][int(key)]
            stats.append([f,phase,typ,role,len(ss),ss.batch.nunique(),wordhash(ss.id),arrayhash(ii)])
    df=pd.DataFrame(stats,columns=['file','stage','membership','source','n','batches','ids_sha256','index_sha256'])
    # Compare all actual observation keys across roles, even across files.
    idx=pd.concat([(p['q'] if rolefile(k,r)==k else p['h']).iloc[i].id for r,i in p['roles'].items()],ignore_index=True)
    assert idx.is_unique and len(idx)==df.n.sum()
    return df
def audit(k,check=False):
    p=eligible(k)
    inputs=source_join(p,check)
    out=E/f'{k}_sources.csv'
    if check:assert out.read_bytes()==inputs.to_csv(index=False).encode()
    else:inputs.to_csv(out,index=False)
    ignored={}
    for which,arm,s in [('test','test','q'),('history','train','h')]:
        group=p[s].target.value_counts()
        ignored[which]=[dict(id=short(x),n=int(group.get(x,0)),reason=('not present by exact symbol' if not group.get(x,0) else 'under 9' if group[x]<9 else 'unresolved KG or exception')) for x in sorted(set(p['src'][arm])-set(p[which]))]
    counts=inputs.groupby('membership').n.sum().astype('int64').to_dict()
    batches=p['q'].loc[p['q'].target.isin(p['test'])].groupby('target').batch.nunique()
    dec,depth=config(k)
    claim=dict(revision=REV,run='joint ten datasets, genetic synchronization M.2.3, no per-target refits',decoder=dec,library=depth,
      screened=dict(test=100,archive=150,validation_excluded=50),retained=dict(test=len(p['test']),archive=len(p['history'])),
      unresolved_or_excluded=ignored,used_membership=counts,used_unmatched=0,used_ambiguous=0,used_violations=0,
      cells_in_files={f:len(p['q'] if f==k else p['h']) for f in {k,rolefile(k,'c:0')}},
      controls_repeated_across_files=len(p['ctrl']) if k=='A' else 0,
      distinct_used_cells=int(inputs.n.sum()),query_batch_range=[int(batches.min()),int(batches.max())],
      all_features=len(p['all_genes']),mapped=len(p['cols']),unmapped_or_nonunique=len(p['all_genes'])-len(p['cols']),
      genes_sha256=wordhash(p['genes']),sources=out.name,sources_sha256=sha(out),
      classifier='From provider obs keys intersect official metadata, fixed report quarantine minus its three named exceptions. Public train arm defines reference lookup only. All active H/T keys disjoint. Control pools c0,c1 history c2 input c3,c4 truth. All roles linked via file + observation-index and ID digest.',
      query_exposure='documented fixed public test' if k=='A' else 'documented test projection by identity, authors response filtering not applied',
      limitations='No row-level training manifest or exact authors loader, base model corpus, training data revisions or contributors to packaged global prior. Internal exposure unknown at row level. The question conditions on released state. No train-only derived axis or baseline.',
      command=f'python src/membership.py {k}'+(' check' if check else ''))
    if check:
        from generate import verify_outputs
        claim['output_binding']=verify_outputs(k,p['test'],p['genes'])
    if not check:
        dump(E/f'{k}_membership.json',claim)
        dump(W/f'{k}_keys.json',dict(test=p['test'],history=p['history'],genes=p['genes'].tolist()))
    else:
        before=load(E/f'{k}_membership.json')
        assert all(before[t]==v for t,v in claim.items() if t not in ['command','output_binding'])
        dump(E/f'{k}_recheck.json',claim)
    print(k,counts,len(p['test']),len(p['history']),len(p['cols']),flush=True)
    return p
if __name__=='__main__':audit(sys.argv[1],'check' in sys.argv)

