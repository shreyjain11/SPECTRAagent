"""Sum selected cells, never using held-out labels during reference extraction."""
from membership import *
from scipy.sparse import csr_matrix
import time
def sumrows(f,cols,indices,ngroups):
    file=W/(f+'.h5ad')
    agg=np.zeros((ngroups,len(cols)),dtype='float64')
    with h5py.File(file,'r',rdcc_nbytes=256*2**20) as h:
        X=h['X']
        dense=isinstance(X,h5py.Dataset)
        n=indices.shape[0]
        step=X.chunks[0] if dense else 3072
        if not dense:
            ptr=X['indptr'][:]
            assert X.attrs['encoding-type']=='csr_matrix'
            assert len(ptr)==n+1
        nread=0
        lo=np.inf
        hi=0
        whole=0
        nonzero=0
        for start in range(0,n,step):
            end=min(n,start+step)
            pos=np.flatnonzero(indices[start:end]>=0)
            if len(pos)==0:continue
            nread+=len(pos)
            groups=indices[pos+start]
            a=csr_matrix((np.ones(len(pos)),(groups,np.arange(len(pos)))),shape=(ngroups,len(pos)))
            if dense:
                # HDF5 sees only the union of permitted rows, even for a shared compressed chunk.
                block=X[start+pos,:][:,cols]
                assert np.isfinite(block).all()
                z=block[block!=0]
                agg+=a@block
            else:
                # Arc H and A are separate files. H contains no test conditions.
                l,r=ptr[start],ptr[end]
                b=csr_matrix((X['data'][l:r],X['indices'][l:r],ptr[start:end+1]-l),
                             shape=(end-start,X.attrs['shape'][1]))[pos][:,cols]
                z=b.data
                agg+=(a@b).toarray()
            if z.size:
                lo=min(lo,float(z.min()))
                hi=max(hi,float(z.max()))
                whole+=int(np.sum(z==np.floor(z)))
                nonzero+=int(z.size)
        assert lo>=0 and hi>0 and nread==int((indices>=0).sum())
    return agg,dict(n=nread,min_nonzero=lo,max=hi,integer_fraction=whole/nonzero)
def transform(v,k):
    return np.log1p(v*(config(k)[1]/v.sum(axis=-1,keepdims=True)))
def reduce(k,phase):
    assert phase in ('truth','reference')
    if k=='B':assert (D/'B-lock.json').exists()
    if phase=='truth':
        assert (D/(k+'-gate.json')).exists()
        assert load(D/(k+'-gate.json'))['eligible']
        assert (E/f'{k}_generation.csv').exists()
        assert (E/f'{k}_long.csv').exists()
    p=eligible(k)
    assert sha(E/f'{k}_sources.csv')==load(E/f'{k}_membership.json')['sources_sha256']
    assert source_join(p).to_csv(index=False).encode()==(E/f'{k}_sources.csv').read_bytes()
    order=phase_names(p,phase)
    groups={name:i for i,name in enumerate(order)}
    ng=len(order)
    extra=64 if phase=='truth' else 0
    agg=np.zeros((ng+extra,len(p['cols'])))
    files=sorted({rolefile(k,name) for name in order})
    details={}
    used={}
    t=time.monotonic()
    for f in files:
        df=p['q'] if f==k else p['h']
        ii=np.full(len(df),-1,dtype=np.int32)
        for name in order:
            if rolefile(k,name)!=f:continue
            ind=p['roles'][name]
            assert np.all(ii[ind]==-1)
            if name in ('c:3','c:4'):
                j=int(name[-1])-3
                ii[ind]=ng+j*32+split_ids(df.iloc[ind],'placebo-v1',32)
            else:ii[ind]=groups[name]
            used[role_id(name)]=ind
        a,stat=sumrows(f,p['cols'],ii,ng+extra)
        agg+=a
        details[f]=stat
        print(k,phase,f,stat,'elapsed',round(time.monotonic()-t,2),flush=True)
    np.savez_compressed(W/f'{k}_{phase}_used.npz',columns=p['cols'],**used)
    def matrix(keys):return np.stack([agg[groups[key]] for key in keys])
    if phase=='truth':
        placebo=agg[ng:].reshape(2,32,-1)
        tc=placebo.sum(axis=1)
        yy=np.stack([matrix([f't{j}:'+g for g in p['test']]) for j in range(2)])
        assert (yy.sum(axis=2)>0).all() and (placebo.sum(axis=2)>0).all()
        out=dict(half=transform(yy,k)-transform(tc,k)[:,None,:],
                 truth=transform(yy.sum(axis=0),k)-transform(tc.sum(axis=0),k),
                 null=transform(placebo[0],k)-transform(placebo[1],k))
    else:
        rc=matrix(['c:0','c:1'])
        ctrl=transform(rc.sum(axis=0),k)
        prompt=transform(agg[groups['c:2']],k)
        hist=transform(matrix(['h:'+g for g in p['history']]),k)
        out=dict(ctrl=ctrl,prompt=prompt,history=hist-ctrl,rc=transform(rc,k))
    assert all(np.isfinite(v).all() for v in out.values())
    np.savez(W/f'{k}_{phase}.npz',**out)
    dump(E/f'{k}_{phase}.json',dict(phase=phase,utc=now(),source_stats=details,
        derived={n:arrayhash(a) for n,a in out.items()},source_list_sha256=sha(E/f'{k}_sources.csv')))
if __name__=='__main__':reduce(*sys.argv[1:3])
