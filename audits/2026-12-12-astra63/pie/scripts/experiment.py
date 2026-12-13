"""Derive blinded query controls and, separately, day-8 measurements. CPU only."""
from common import *
import h5py,sys,collections,time,concurrent.futures
from gwps_fetch import path as day8
day6=work/'ReplogleWeissman2022_K562_essential.h5ad'
def source(tag):
    file=day8 if tag=='gwps' else day6
    assert digest(file)==read(ev/f'{tag}_file.json')['sha256']
    return file
def index(f):
    group=f['obs/perturbation']
    names=group['categories'].asstr()[:].tolist()
    codes=group['codes'][:].astype(int)
    assert len(names)==len(set(names)) and codes.min()==0 and codes.max()==len(names)-1
    c=names.index('control')
    assert (f['obs/nperts'][:]==(codes!=c)).all()
    assert list(f['obs/cell_line/categories'].asstr()[:])==['K562']
    return names,codes,c
def genes(f):
    vals=f['var/gene_name'].asstr()[:].tolist()
    assert len(vals)==len(set(vals))==f['X'].shape[1]
    return vals
def intersect(*vocab):
    sets=[set(g) for g in vocab]
    return [g for g in read(dirs['A']/'meta.json')['genes'] if all(g in s for s in sets)]
def verify_identity(f,names,codes,ctl):
    ids=f['obs/gene_id/categories'].asstr()[:].tolist()
    G=f['obs/gene_id/codes'][:].astype(int)
    pairs=np.unique(codes.astype('int64')*(len(ids)+1)+(G+1))
    mapping=collections.defaultdict(set)
    for num in pairs:
        a,b=divmod(num,len(ids)+1)
        if b and a!=ctl:mapping[names[a]].add(ids[b-1].split('.')[0])
    train=read(dirs['A']/'meta.json')['pert_ensembl']
    pool=collections.Counter(p for v in read(sp/'train.json').values() for p in v)
    count=np.bincount(codes)
    candidates={v for i,v in enumerate(names) if count[i]>=30 and pool[v]>=2}
    conflicts={p for p in candidates if p in mapping and p in train and mapping[p]!={train[p].split('.')[0]}}
    checked={p for p in candidates if p in mapping and p in train}
    print('ID checks',len(candidates),len(checked),len(conflicts),flush=True)
    assert not conflicts
    return dict(id_checked=len(checked),conflicts=len(conflicts),symbol_only=len(candidates-checked))
def take(args):
    """One physical chunk of rows. Only requested positions leave HDF5."""
    filename,lo,indices=args
    with h5py.File(filename,'r',rdcc_nbytes=2**20) as f:
        x=f['X'][indices,:]
        assert np.isfinite(x).all() and (x>=0).all() and (x==np.floor(x)).all() and x.max()<65536
        return indices,x.astype('<u2')
def blocks(file,selected):
    with h5py.File(file,'r') as f:
        n=f['X'].shape[0]
        stride=f['X'].chunks[0]
    chunks=[]
    for lo in range(0,n,stride):
        pos=lo+np.flatnonzero(selected[lo:lo+stride])
        if len(pos):chunks.append((file,lo,pos))
    start=time.monotonic()
    with concurrent.futures.ProcessPoolExecutor(int(os.environ.get('PIE_CPUS','5'))) as pool:
        for j,(idc,data) in enumerate(pool.map(take,chunks)):
            if j in [4,49,len(chunks)-1]:print('HDF5 row blocks',j+1,len(chunks),round(time.monotonic()-start,1),flush=True)
            yield idc,data
def norm(x):
    x=np.ascontiguousarray(x,np.float32)
    scale=x.sum(1,dtype=np.float64).astype(np.float32)/np.float32(10000)
    assert (scale>0).all()
    x/=scale[:,None]
    return np.log1p(x,out=x)
def hashes(x):
    return [hashlib.blake2b(row,digest_size=16).digest() for row in np.ascontiguousarray(x,'<u2')]
def order(axis,subset):
    ix={g:i for i,g in enumerate(axis)}
    return [ix[g] for g in subset]
def auxiliary():
    f6=source('essential')
    with h5py.File(f6,'r') as f:
        vocab=genes(f)
        n,codes,c=index(f)
    g=intersect(vocab)
    h=order(vocab,g)
    print(len(codes),len(g),len(n),int((codes==c).sum()),flush=True)
    # Preserve raw counts locally for comparing fingerprints on a further intersection.
    x=np.lib.format.open_memmap(work/'day6_raw.npy',mode='w+',shape=(len(codes),len(g)),dtype='<u2')
    for ii,v in blocks(f6,np.ones(len(codes),bool)):x[ii]=v[:,h]
    x.flush()
    q=norm(x[codes==c]).mean(0,dtype=float)
    a=read(dirs['A']/'meta.json')
    ac=load('A','ctrl_means')[a['context_to_id']['k562'],order(a['genes'],g)]
    diff=np.abs(q-ac)
    # Coverage and profile concordance anchor the distinct source files to the processed release.
    sizes=dict(zip(n,np.bincount(codes)))
    test=read(sp/'test.json')['replogle.k562']
    save(work/'day6_vocab.json',g)
    save(ev/'essential_check.json',dict(cells=len(codes),controls=int((codes==c).sum()),conditions=len(n)-1,
        shared_genes=len(g),matched_A_symbols=len(set(test)&set(n)),ctrl_max_abs=diff.max(),
        ctrl_mean_abs=diff.mean(),control_corr=np.corrcoef(q,ac)[0,1],source_count_matrix_sha=digest(work/'day6_raw.npy')))
def controlled():
    """No extraction of any non-control cell expression from the day-8 file."""
    f8=source('gwps')
    with h5py.File(f8,'r') as f:
        names,ids,ctl=index(f)
        vocab=genes(f)
        identity=verify_identity(f,names,ids,ctl)
        batch=f['obs/batch'][:]
    g=intersect(vocab)
    h=order(vocab,g)
    g6=read(work/'day6_vocab.json')
    common=intersect(vocab,g6)
    h6=order(g6,common)
    h8=order(vocab,common)
    prev=np.load(work/'day6_raw.npy',mmap_mode='r')
    fingerprints=set()
    for i in range(0,len(prev),2048):fingerprints.update(hashes(prev[i:i+2048][:,h6]))
    np.save(work/'d6_hashes.npy',np.array(sorted(fingerprints),dtype='V16'))
    control=ids==ctl
    ctrlpos=np.flatnonzero(control)
    profiles=np.empty((len(ctrlpos),len(h)),np.float32)
    overlap=0
    for ii,x in blocks(f8,control):
        assert control[ii].all()
        overlap+=sum(k in fingerprints for k in hashes(x[:,h8]))
        profiles[np.searchsorted(ctrlpos,ii)]=norm(x[:,h])
    assert not overlap
    ctrl=profiles.mean(0,dtype=float)
    ctrlhalves=np.array([profiles[i::2].mean(0,dtype=float) for i in [0,1]])
    assert np.isfinite(ctrl).all()
    np.save(work/'independent_ctrl.npy',ctrlhalves)
    ctrl=ctrl[None,:].astype(np.float32)
    dst=dirs['C'];dst.mkdir(parents=True,exist_ok=True)
    arr={'ctrl_means':ctrl,'ctx_ids':np.zeros(len(names)-1,np.int32),'pert_ids':np.arange(len(names)-1,dtype=np.int32)}
    for k,v in arr.items():np.save(dst/(k+'.npy'),v)
    active=[s for i,s in enumerate(names) if i!=ctl]
    count=dict(zip(names,np.bincount(ids)))
    save(work/'C_counts.json',{s:int(count[s]) for s in active})
    dig={k+'.npy':digest(dst/(k+'.npy')) for k in arr}
    save(dst/'meta.json',dict(format_version=1,dataset='gwps',genes=g,context_to_id={'k562':0},
        pert_to_id={s:i for i,s in enumerate(active)},pert_ensembl={},pert_kind='gene',control_label='control',
        num_rows=len(active),num_genes=len(g),num_contexts=1,num_perts=len(active),controls_only=False,
        tool_version='1.0-audit',array_sha256=dig))
    A=read(dirs['A']/'meta.json')
    ac=load('A','ctrl_means')[A['context_to_id']['k562'],order(A['genes'],g)]
    assert not np.array_equal(ac,ctrl[0])
    save(ev/'C_controls.json',dict(**identity,source_file=read(ev/'gwps_file.json')['sha256'],release_n=len(ids),
        control_n=len(ctrlpos),control_row_indices_sha=sha(ctrlpos.astype('<i8').tobytes()),control_sha=dig['ctrl_means.npy'],
        count_map_sha=digest(work/'C_counts.json'),control_batches=len(np.unique(batch[ctrlpos])),batches=len(np.unique(batch)),
        ctrl_vs_A_mean_abs=np.abs(ctrl[0]-ac).mean(),ctrl_vs_A_corr=np.corrcoef(ctrl[0],ac)[0,1],
        shared_gene_count=len(g),source_gene_count=len(vocab),fingerprint_genes=len(common),
        day6_distinct_cells=len(fingerprints),day8_controls_duplicating_day6=overlap))
def outcomes():
    assert (ev/'frozen_C.json').exists() and (ev/'inference_C.json').exists()
    f8=source('gwps')
    with h5py.File(f8,'r') as f:
        names,ids,ctl=index(f);vocab=genes(f);batch=f['obs/batch'][:]
    join=read(ev/'join_C.json')
    expected=[keys_c[entry['row']][1] for entry in join] if (keys_c:=keys('C')) else []
    assert all(sid(s)==r['unit'] for s,r in zip(expected,join,strict=True))
    remap=np.full(len(names),-1,int)
    remap[[names.index(g) for g in expected]]=np.arange(len(expected))
    groups=remap[ids]
    select=groups>=0
    assert not (ids[select]==ctl).any()
    # Prespecified count sensitivity, same units and same fitted model.
    fixed=np.zeros_like(select)
    sort_index=np.argsort(groups,kind='stable')
    boundaries=np.searchsorted(groups[sort_index],np.arange(len(expected)+1))
    for i,p in enumerate(expected):
        rng=np.random.default_rng(int(sid(p),16))
        fixed[rng.choice(sort_index[boundaries[i]:boundaries[i+1]],30,replace=False)]=True
    assert np.all(np.bincount(groups[fixed])==30)
    G=read(dirs['C']/'meta.json')['genes']
    h=order(vocab,G)
    h8=order(vocab,intersect(vocab,read(work/'day6_vocab.json')))
    buf=np.load(work/'d6_hashes.npy').tobytes()
    fingerprints={buf[i:i+16] for i in range(0,len(buf),16)}
    overlap=0
    seen=set()
    sums=np.zeros((2,len(join),len(G)),float)
    equal_depth=np.zeros((len(join),len(G)),float)
    n=np.zeros(sums.shape[:2],int)
    rowids=[]
    for ii,x in blocks(f8,select):
        hashes8=hashes(x[:,h8])
        overlap+=sum(k in fingerprints for k in hashes8)
        seen.update(hashes8)
        rowids.append(ii)
        a=norm(x[:,h])
        for r,i in enumerate(groups[ii]):
            j=n[:,i].sum()%2
            sums[j,i]+=a[r]
            if fixed[ii[r]]:equal_depth[i]+=a[r]
            n[j,i]+=1
    assert overlap==0
    counts=read(work/'C_counts.json')
    assert np.array_equal(n.sum(0),[counts[p] for p in expected])
    delta=sums.sum(0)/n.sum(0)[:,None]-load('C','ctrl_means')[0]
    halves=sums/n[:,:,None]-np.load(work/'independent_ctrl.npy')[:,None,:]
    assert np.isfinite(delta).all() and np.isfinite(halves).all()
    np.savez(work/'day8_outcomes.npz',delta=delta,half=halves,count=n.sum(0),unit=[sid(p) for p in expected],
        fixed30=equal_depth/30-load('C','ctrl_means')[0])
    save(ev/'C_measurements.json',dict(file_sha=digest(work/'day8_outcomes.npz'),cells=int(n.sum()),distinct=len(seen),
        cross_screen_cell_matches=overlap,measurement_rows_sha=sha(np.concatenate(rowids).astype('<i8').tobytes()),
        group_counts_sha=sha(n.astype('<i8').tobytes()),batches=len(np.unique(batch[select])),
        cell_extremes=[n.sum(0).min(),n.sum(0).max()],median=np.median(n.sum(0)),utc=now()))
if __name__=='__main__':{'auxiliary':auxiliary,'controls':controlled,'outcomes':outcomes}[sys.argv[1]]()
