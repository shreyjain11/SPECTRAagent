"""Review aid. No model dependency. Independently rejoin compact evidence or pinned metadata."""
import hashlib,json,sys
from pathlib import Path
import pandas as pd, numpy as np
from scipy.stats import norm
here=Path(__file__).resolve().parents[1]
ev=here/'evidence'
res=here/'results'
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def extract(train_only=False):
    """Independently reconstruct source rows from split JSON, ctx_ids, pert_ids, and vocabulary."""
    from common import refs,sp,dirs,datasets,work,sid,splits
    from fetch import checkfile
    files=read(ev/'files_base.json')
    desired=['preprocessed/meta.json','preprocessed/ctx_ids.npy','preprocessed/pert_ids.npy']
    paths={}
    for rec in files:
        n=rec['repo'];f=rec['file']
        if rec['revision']!=refs[n]:raise ValueError('revision conflict')
        if (n==datasets['A'] and f in desired) or n==splits:
            p=work/n/f
            if not p.exists():
                checkfile(n,f,{'size':rec['bytes'],'blobId':rec['git'],'lfs':{'sha256':rec['sha256']}})
            assert sha(p)==rec['sha256']
            paths[f]=p
    assert sha(sp/'train.json')==read(ev/'split_audit_A.json')['train_sha256']
    meta=read(paths[desired[0]])
    c=dict((j,k) for k,j in meta['context_to_id'].items())
    p=dict((j,k) for k,j in meta['pert_to_id'].items())
    a=np.load(paths[desired[1]])
    b=np.load(paths[desired[2]])
    rows={(c[i],p[j]):r for r,(i,j) in enumerate(zip(a,b,strict=True))}
    assert len(rows)==meta['num_rows']
    roles={}
    for s,f in [('train',sp/'train.json'),('validation',sp/'val.json'),('test',sp/'test.json'),
                ('other_test',sp.parent.parent/'unseen_pert/k562/test.json'),
                ('joint_test',sp.parent.parent/'unseen_ctx_pert/k562/test.json')]:
        for k,items in read(f).items():
            for item in items:
                dataset,ctx=k.split('.')
                assert dataset=='replogle'
                row=rows[(ctx,item)]
                assert row not in roles
                roles[row]=s
    assert len(roles)==len(rows)
    idx=pd.DataFrame([dict(row=r,context=c,unit=sid(k),split=roles[r]) for (c,k),r in rows.items()]).sort_values('row')
    if train_only:idx.to_csv(ev/'source_index.csv',index=False)
    else:pd.testing.assert_frame_equal(idx.reset_index(drop=True),pd.read_csv(ev/'source_index.csv',dtype={'unit':str}))
    return idx
def verify(panel):
    idx=pd.read_csv(ev/'source_index.csv',dtype={'unit':str}).set_index('row')
    assert idx.index.is_unique and not idx.duplicated(['context','unit']).any()
    tr=idx[idx.split=='train']
    assert set(tr.context)=={'jurkat','rpe1','hepg2'}
    assert set(idx[idx.split=='validation'].context)==set(tr.context)
    join=read(ev/f'join_{panel}.json')
    data=read(ev/f'split_audit_{panel}.json')
    assert sha(ev/f'join_{panel}.json')==data['join_sha256']
    assert data['verified_actual_evidence_donors']==len(tr)
    pool=tr.reset_index().groupby('unit').row.agg(list).to_dict()
    table=pd.read_csv(res/f'prospective_rows_{panel}.csv',dtype={'unit':str})
    assert len(join)==len(table) and not table.duplicated(['unit','line']).any()
    n=0
    for (i,r),j in zip(table.iterrows(),join,strict=True):
        assert (j['line'],j['unit'])==(r.line,r.unit)
        expect=pool[j['unit']]
        assert expect and sorted(j['sources'])==expect
        assert len(expect)==r.n_donor
        assert '+'.join(sorted(idx.loc[expect,'context']))==r.source_set
        assert j['line'] not in set(tr.context)
        if panel=='A':
            q=idx.loc[j['row']]
            assert q.split=='test' and q.context==j['line'] and q.unit==j['unit']
        n+=len(expect)
    assert n==data['baseline_and_proxy_links']
    if panel=='A':assert len(table)==(idx.split=='test').sum()
    m=read(ev/f'panel_{panel}.json')
    multi=table[table.n_donor>=2]
    t=multi.groupby('unit').agreement.mean().round(3)
    u=pd.read_csv(res/f'prospective_{panel}.csv',dtype={'unit':str}).set_index('unit').sort_index()
    assert np.allclose(t,u.agreement.round(3))
    for k in [5,10]:
        b=np.searchsorted(np.quantile(t,np.arange(1,k)/k),t,side='left')+1
        assert np.array_equal(b,u[f'agreement{k}'])
        assert (np.diff(t.groupby(b).mean())>0).all()
    counts=u.agreement5.value_counts()
    h=norm.ppf(1-.05/8)*.25*np.sqrt(1/counts[1]+1/counts[5])
    assert abs(h-m['agreement']['plan_halfwidth'])<1e-10
    if panel in ['A','C']:
        final=read(ev/f'split_audit_{panel}_final.json')
        assert sha(res/f'scores_{panel}.csv')==final['scores']
        assert final['output_npz_sha256']==read(ev/f'inference_{panel}.json')['sha256']
        for k,v in read(ev/f'frozen_{panel}.json')['sha256'].items():assert sha(here/k)==v,k
    return dict(panel=panel,conditions=len(table),multi_units=len(t),source_links=n,
        distinct=t.nunique(),min_fifth=counts.min(),planned_halfwidth=h,pass_gate=m['agreement']['adequate'])
def compute(panel,axis='agreement'):
    r=pd.read_csv(res/f'scores_{panel}.csv',dtype={'unit':str})
    u=pd.read_csv(res/f'prospective_{panel}.csv',dtype={'unit':str})
    x=r.groupby('unit')[['pie','mean']].mean().join(u.set_index('unit')[axis+'5']).dropna()
    lines=[]
    for field in ['pie','mean']:
        h=x.loc[x[axis+'5']==5,field]
        l=x.loc[x[axis+'5']==1,field]
        D=h.mean()-l.mean()
        se=np.hypot(h.sem(),l.sem())
        alpha=.0125 if field=='pie' else .05
        z=norm.ppf(1-alpha/2)
        d=read(ev/f'decision_{panel}.json')[axis]
        truth=d['gap'] if field=='pie' else d['secondary']['mean']
        assert np.allclose([D,D-z*se,D+z*se],[truth[k] for k in ['estimate','lower','upper']])
        lines.append(dict(panel=panel,method=field,units=len(x),high=h.mean(),low=l.mean(),gap=D,
                          confidence=1-alpha,lower=D-z*se,upper=D+z*se))
    return pd.DataFrame(lines)
if __name__=='__main__':
    if '--extract' in sys.argv:extract(True)
    if '--online' in sys.argv:extract()
    for panel in ['A','B','C']:
        if (ev/f'panel_{panel}.json').exists():
            print(verify(panel))
            if panel!='B':print(compute(panel).round(4).to_string(index=False))
