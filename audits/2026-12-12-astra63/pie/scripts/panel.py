"""Prospective construction without opening held-out response rows."""
from common import *
import pandas as pd, sys, collections
from scipy.stats import norm
from sklearn.cluster import KMeans
from threadpoolctl import threadpool_limits
import yaml
axes=['agreement','basal']
z=norm.ppf(1-.05/8)
def cos(x,y):
    x,y=np.asarray(x,float),np.asarray(y,float)
    den=np.linalg.norm(x,axis=-1)*np.linalg.norm(y,axis=-1)
    return (x*y).sum(-1)/np.where(den==0,1,den)
def colmap(old,new):
    pos={v:i for i,v in enumerate(old)}
    return np.array([pos[v] for v in new])
def training_probe():
    tr=read(sp/'train.json')
    rows=collections.defaultdict(list)
    for i,(c,p) in enumerate(keys('A')):
        if p in tr.get('replogle.'+c,[]):rows[p].append(i)
    X=load('A','delta_p')
    G=read(dirs['A']/'meta.json')['genes']
    vals=[]
    for p,rr in rows.items():
        if len(rr)!=3:continue
        a=X[rr].astype(float)
        if p in G:a[:,G.index(p)]=0
        vals.extend(cos(a,(a.sum(0)-a)/2))
    return dict(train_triplets=len(vals)//3,sd=np.std(vals),mean=np.mean(vals))
def bins(x,n):
    cuts=np.quantile(x,np.arange(1,n)/n)
    return np.searchsorted(cuts,x,side='left')+1,cuts
def check_levels(u,axis,panel):
    x=u[axis].round(3).dropna()
    desc={'units':len(x),'distinct':x.nunique(),'tied_excess':len(x)-x.nunique(),
          'max_multiplicity':x.value_counts().max(),'min':x.min(),'max':x.max()}
    ok=desc['distinct']>=40
    for n in [5,10]:
        b,cuts=bins(x,n)
        u.loc[x.index,f'{axis}{n}']=b
        sub=[]
        for i in range(n,0,-1):
            ix=x.index[b==i]
            s=x.loc[ix]
            assert len(ix)>0
            d=dict(level=i,units=len(ix),rows=int(u.loc[ix,'nlines'].sum()),mean=s.mean(),min=s.min(),
                max=s.max(),median=s.median(),sd=s.std(),distinct=s.nunique(),
                lines={k:int(u.loc[ix,k].sum()) for k in u.columns if k.startswith('line_')},
                donors={k:int(v) for k,v in u.loc[ix,'source_set'].value_counts().items()})
            sub.append(d)
        desc[str(n)]={'cuts':list(cuts),'levels':sub}
        dif=-np.diff([d['mean'] for d in sub])
        ok &= min(dif)>0 and min(d['units'] for d in sub)>=(80 if n==5 else 30)
        if n==5:
            hw=z*.25*np.sqrt(1/sub[0]['units']+1/sub[-1]['units'])
            desc['plan_halfwidth']=hw
            ok &= hw<=.09 and min(dif)>=.005 and min(min(d['lines'].values()) for d in sub)>0
            if panel=='B':
                a=read(ev/'panel_A.json')[axis]
                desc['centers_in_A']=sum(a['min']<=d['mean']<=a['max'] for d in sub)
                ok &= desc['centers_in_A']>=3
    desc['adequate']=bool(ok)
    return desc
def make(panel):
    binding=read(ev/f'split_audit_{panel}.json')
    assert binding['join_sha256']==digest(ev/f'join_{panel}.json')
    a=read(dirs['A']/'meta.json')
    t=read(dirs[panel]/'meta.json')
    G=read(work/f'controls_{panel}'/'meta.json')['genes']
    J=colmap(a['genes'],G)
    TX=load('A','delta_p')
    tc=load('A','ctrl_means')[:,J].astype(float)
    qc=load(panel,'ctrl_means')[:,colmap(t['genes'],G)].astype(float)
    Q=keys(panel); train_keys=keys('A')
    tr=read(sp/'train.json'); trainset={(k.split('.')[1],p) for k,v in tr.items() for p in v}
    features=[]; baseline=[]; symbols={}
    for e in read(ev/f'join_{panel}.json'):
        line,p=Q[e['row']]; ii=e['sources']; K=len(ii)
        assert sid(p)==e['unit'] and e['line']==line
        assert all(train_keys[j] in trainset and train_keys[j][1]==p for j in ii)
        assert len(ii)==sum(p in v for v in tr.values())
        ctxs=[train_keys[j][0] for j in ii]
        A=tc[[a['context_to_id'][c] for c in ctxs]]
        C=qc[e['control_row']]
        assert t['context_to_id'][line]==e['control_row']
        X=TX[ii][:,J].astype(float)
        assert np.isfinite(X).all()
        own=G.index(p) if p in G else -1
        if own>=0:X[:,own]=0
        baseline.append(X.mean(0))
        symbols[e['unit']]=p
        d=dict(unit=e['unit'],line=line,n_donor=K,source_set='+'.join(sorted(ctxs)),
            own_control=C[own] if own>=0 else np.nan,train_rms=np.sqrt((X**2).mean()),
            own_present=int(own>=0))
        if K>1:
            f=np.clip(np.sqrt((C+.01)/(A+.01)),.5,2)
            projected=f*X
            d['agreement']=cos(X,(projected.sum(0)-projected)/(K-1)).mean()
            d['unscaled']=cos(X,(X.sum(0)-X)/(K-1)).mean()
            if own>=0:d['basal']=np.exp(-np.abs(np.log((C[own]+.01)/(A[:,own]+.01)))).mean()
        features.append(d)
    np.save(work/f'mean_{panel}.npy',np.stack(baseline))
    frame=pd.DataFrame(features)
    frame.to_csv(res/f'prospective_rows_{panel}.csv',index=False,float_format='%.12g')
    multi=frame[frame.n_donor>=2]
    g=multi.groupby('unit')
    u=g.mean(numeric_only=True)
    u['source_set']=g.source_set.first()
    u['nlines']=g.size()
    u['half']=[int(v[0],16)//8 for v in u.index]
    for line in sorted(frame.line.unique()):u['line_'+line]=g.line.agg(lambda x:int(line in set(x)))
    # Group correlated entities for sensitivity only, independent of response profiles.
    p=work/sources/'string_space'
    E=np.load(p/'embeddings.npy',mmap_mode='r')
    lookup={k:i for i,k in enumerate(read(p/'meta.json')['keys'])}
    alias=yaml.safe_load((assets/'upstream/src/pie/sources/curated_aliases.yaml').read_text())['string_space']
    rows=np.array([lookup.get(symbols[i],lookup.get(alias.get(symbols[i]),-1)) for i in u.index])
    Z=E[rows[rows>=0]].astype(float);Z/=np.maximum(1e-8,np.linalg.norm(Z,axis=1,keepdims=True))
    with threadpool_limits(1):
        groups=KMeans(n_clusters=50,n_init=10,random_state=841).fit_predict(Z)
    u['block']=np.arange(len(rows))+50
    u.loc[rows>=0,'block']=groups
    stats={'rows':len(frame),'multi_rows':len(multi),'n_units':len(u),'block_missing':int((rows<0).sum()),
        'unit_lines':dict(u.nlines.value_counts().items()),'pilot':training_probe(),
        'baseline_sha':digest(work/f'mean_{panel}.npy'),'output_gene_hash':sha(json.dumps(G).encode())}
    for axis in axes:stats[axis]=check_levels(u,axis,panel)
    u.to_csv(res/f'prospective_{panel}.csv',float_format='%.12g')
    save(ev/f'panel_{panel}.json',stats)
    print(stats['rows'],stats['multi_rows'],stats['n_units'])
    for axis in axes:
        s=stats[axis]
        print(axis,s['adequate'],s['units'],s['distinct'],s['plan_halfwidth'],
          [(r['units'],round(r['mean'],4)) for r in s['5']['levels']])
if __name__=='__main__':make(sys.argv[1])
