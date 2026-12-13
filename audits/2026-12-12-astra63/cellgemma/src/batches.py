"""Finish cycle 1. Recreate the measured arrays and assess batch composition without changing the test."""
from score import *
from reduce import sumrows,transform
def check(k):
    start=now()
    parts=assignments()
    exc=authors()
    kg=load(asset('kg_sentences.json'))
    keys=load(W/f'{k}_keys.json')
    names=keys['test']
    hist=keys['history']
    q,g=metadata(k)
    h,hg=metadata('H') if k=='A' else (q,g)
    assert np.array_equal(g,hg)
    tt=dict(q.target.value_counts())
    hh=dict(h.target.value_counts())
    assert names==sorted([s for s in parts['test'] if tt.get(s,0)>=9 and s not in exc and s in kg and kg[s].split()[0]==s],key=short)
    assert hist==sorted([s for s in parts['train'] if hh.get(s,0)>=9],key=short)
    assert set(hist).isdisjoint(set(parts['test'])|set(parts['validation']))
    ctrl='NON-TARGETING' if k=='A' else 'CONTROL'
    ref=np.load(W/f'{k}_reference_used.npz')
    test=np.load(W/f'{k}_truth_used.npz')
    cols=ref['columns']
    assert np.array_equal(cols,test['columns']) and np.array_equal(g[cols],keys['genes'])
    percell=[]
    # Derive ground-truth groups from the actual indices consumed, then independently
    # look up original metadata, checking every index, every name and completeness.
    fq=np.full(len(q),-1)
    fh=np.full(len(h),-1)
    hmask=h.target==ctrl
    batches,bin_id=np.unique(h.loc[hmask,'batch'].to_numpy(),return_inverse=True)
    bid=np.full(len(h),-1,dtype=int)
    bid[np.flatnonzero(hmask)]=bin_id
    counts=np.zeros((len(names),len(batches)),dtype=np.int64)
    ctrl_support=np.zeros((5,len(batches)),dtype=np.int64)
    for i,s in enumerate(names):
        x=[test[f't{j}:'+short(s)] for j in [0,1]]
        ix=np.r_[x[0],x[1]]
        assert len(ix)>0 and len(ix)==tt[s] and (q.iloc[ix].target==s).all()
        for j,u in enumerate(x):fq[u]=2*i+j
        percell.extend(q.iloc[ix].id)
        b=pd.Categorical(q.iloc[ix].batch,categories=batches).codes
        assert b.min()>=0
        counts[i]=np.bincount(b,minlength=len(batches))
    offset=2*len(names)
    for i,s in enumerate(hist):
        ix=ref['h:'+short(s)]
        assert len(ix)>0 and len(ix)==hh[s] and (h.iloc[ix].target==s).all()
        fh[ix]=offset+i
        percell.extend(h.iloc[ix].id)
    cstart=offset+len(hist)
    for j in range(5):
        ix=(ref if j<3 else test)['c:'+str(j)]
        assert len(ix)>0 and hmask.iloc[ix].all()
        percell.extend(h.iloc[ix].id)
        ctrl_support[j]=np.bincount(bid[ix],minlength=len(batches))
        fh[ix]=cstart+j if j<3 else cstart+3+(j-3)*len(batches)+bid[ix]
    assert sum(ctrl_support.sum(axis=1))==hmask.sum()
    assert len(percell)==len(set(percell))
    assert len(percell)==load(E/f'{k}_recheck.json')['distinct_used_cells']
    assert (np.ptp(ctrl_support,axis=0)<=1).all()
    n=cstart+3+2*len(batches)
    if k=='B':
        assert not ((fq>=0)&(fh>=0)).any()
        raw,_=sumrows(k,cols,np.maximum(fq,fh),n)
    else:
        a,_=sumrows(k,cols,fq,n)
        b,_=sumrows('H',cols,fh,n)
        raw=a+b
    H=raw[offset:cstart]
    rc=raw[cstart:cstart+2].sum(axis=0)
    archive=transform(H,k)-transform(rc,k)
    r=np.load(W/f'{k}_reference.npz')
    assert np.array_equal(archive,r['history']) and np.array_equal(transform(raw[cstart+2],k),r['prompt'])
    assert arrayhash(archive.mean(axis=0))==load(E/f'{k}_baseline.json')['baseline_sha256']
    true=raw[:offset].reshape(-1,2,len(cols))
    control=raw[cstart+3:].reshape(2,len(batches),len(cols))
    cell=transform(true.sum(axis=1),k)
    delta=cell-transform(control.sum(axis=(0,1)),k)
    t=np.load(W/f'{k}_truth.npz')
    assert np.array_equal(delta,t['truth'])
    assert np.array_equal(transform(true.transpose(1,0,2),k)-transform(control.sum(axis=1),k)[:,None,:],t['half'])
    # Hold all original levels, readouts, predictions and cells fixed.
    nb=ctrl_support[3:].sum(axis=0)
    assert np.all(nb[counts.sum(0)>0]>0)
    weights=counts/np.maximum(nb,1)
    matched=cell-transform(weights@control.sum(axis=0),k)
    info=pd.read_csv(D/f'{k}-features.csv.gz')
    use=info.eligible.to_numpy()
    lv=levels(cosine(archive)[use],5)
    assert np.array_equal(lv+1,info.loc[use,'level5'])
    output=np.load(R/f'{k}_decoded.npz')['model'].T[:,use]
    before=contrast(output,delta[:,use],lv)
    np.testing.assert_allclose(before.mean(),load(R/f'{k}_stats.json')['main']['mean'],atol=1e-12)
    after=contrast(output,matched[:,use],lv)
    tv=.5*np.abs(counts/counts.sum(axis=1,keepdims=True)-nb/nb.sum()).sum(axis=1)
    tab=pd.DataFrame(dict(case=[short(s) for s in names],batches=(counts>0).sum(1),cells=counts.sum(1),
                         batch_TV=tv,original=before,matched=after))
    tab.to_csv(R/f'{k}_batch_check.csv',index=False)
    stats=dict(started=start,completed=now(),panel=k,batches=len(batches),min_truth_controls_in_query_batches=int(nb[counts.sum(0)>0].min()),
          max_pool_count_difference=int(np.ptp(ctrl_support,axis=0).max()),median_batch_TV=float(np.median(tv)),
          supported_query_cells=int(counts.sum()),rejoined_unique_cells=len(percell),reference_entries=int(archive.size),
          test_entries=int(delta.size),exact_reaggregation=['history','mean','prompt','test','half1','half2','level5'],
          design='Exploratory finish check. Weight disjoint truth controls to match each condition batch mixture before pooling counts. No changes to assignment or coverage.',
          main=interval(before),matched=interval(after),change=interval(after-before))
    dump(E/f'{k}_batch_review.json',stats)
    print(k,stats,flush=True)
if __name__=='__main__':check(sys.argv[1])
