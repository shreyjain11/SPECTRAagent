"""Exact .npy byte slices for the token lookup. Never serve a sparse hole."""
from fetch import *
import yaml, threading
from collections import Counter
p=work/sources/'ncbi_text'
out=p/'embeddings.npy'
idx=read(p/'meta.json')['keys']
offs=np.load(p/'offsets.npy')
alias=yaml.safe_load((assets/'upstream/src/pie/sources/curated_aliases.yaml').read_text())['ncbi_text']
def token_index(k):
    key=k if k in idx else alias.get(k)
    return idx.index(key) if key in idx else None
def span(i):
    return 128+4096*int(offs[i]),128+4096*int(offs[i+1])
def verify(queries):
    saved=read(ev/'ranges.json')
    assert digest(p/'offsets.npy')==saved['offsets_sha256']
    with out.open('rb') as f:
        assert sha(f.read(128))==saved['header']
        for k in set(queries):
            i=token_index(k)
            if i is None:continue
            a,b=span(i)
            f.seek(a)
            assert saved['slices'][str(i)]==[a,b,sha(f.read(b-a))]
def download():
    counts=Counter(x for t in read(sp/'train.json').values() for x in t)
    queries=set(read(sp/'test.json')['replogle.k562'])|{k for k,v in counts.items() if v>=2}
    ii=sorted({token_index(k) for k in queries}-{None})
    u=url(sources,'ncbi_text/embeddings.npy')
    e=index(sources)['ncbi_text/embeddings.npy']
    header=get(u,0,128)
    assert header.startswith(b'\x93NUMPY') and e['size']==128+4096*offs[-1]
    if not out.exists():
        with out.open('wb') as f:
            f.write(header)
            f.truncate(e['size'])
    x=np.load(out,mmap_mode='r')
    assert x.dtype==np.float16 and x.shape==(offs[-1],2048)
    mutex=threading.Lock()
    log=p/'tokens.log'
    seen={s.split()[0]:s.split()[1] for s in log.read_text().splitlines()} if log.exists() else {}
    def fetch(i):
        a,b=span(i)
        with out.open('r+b') as f:
            f.seek(a)
            if str(i) in seen and sha(f.read(b-a))==seen[str(i)]:return [a,b,seen[str(i)]]
            v=get(u,a,b)
            assert len(v)==b-a
            f.seek(a)
            f.write(v)
        h=sha(v)
        with mutex:
            with log.open('a') as g:g.write(f'{i} {h}\n')
        return [a,b,h]
    print('token slices, bytes',len(ii),sum(span(i)[1]-span(i)[0] for i in ii),flush=True)
    with futures.ThreadPoolExecutor(6) as pool:
        slices=dict(zip(map(str,ii),pool.map(fetch,ii),strict=True))
    save(ev/'ranges.json',{'source':u,'upstream_full_sha256':e['lfs']['sha256'],'upstream_full_bytes':e['size'],
        'offsets_sha256':digest(p/'offsets.npy'),'header':sha(header),'slices':slices,
        'integrity':'Pinned HTTPS 206 incl Content-Range and local slice SHA256. Full token file not downloaded.'})
    verify(queries)
if __name__=='__main__':download()
