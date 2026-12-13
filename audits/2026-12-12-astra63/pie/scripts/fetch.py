"""Verify the pinned input files. Cache only requested HF artifacts."""
from common import *
import concurrent.futures as futures, requests, tarfile, io, sys, time
def get(url,start=None,end=None):
    for i in range(5):
        try:
            hdrs={} if start is None else {'Range':f'bytes={start}-{end-1}'}
            with requests.get(url,headers=hdrs,timeout=(20,120),stream=True) as r:
                r.raise_for_status()
                if start is not None:
                    assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {start}-{end-1}/')
                return r.content
        except Exception:
            if i==4:raise
            time.sleep(2**i)
def repo(n):return ('models' if n==models else 'datasets')+'/arcinstitute/'+n
def index(n):
    path=work/(n+'.json')
    if not path.exists():path.write_bytes(get('https://huggingface.co/api/'+repo(n)+'/revision/'+refs[n]+'?blobs=true'))
    meta=read(path)
    assert meta['sha']==refs[n] and meta['id'].lower()==('arcinstitute/'+n).lower()
    return {d['rfilename']:d for d in meta['siblings']}
def url(n,k):
    return 'https://huggingface.co/'+repo(n).removeprefix('models/')+'/resolve/'+refs[n]+'/'+k
def checkfile(n,k,info):
    p=assets/Path(k).name if n==models else work/n/k
    sz=info['size']
    if not p.exists():
        if n==models:raise RuntimeError('retrieve model first')
        p.parent.mkdir(parents=True,exist_ok=True)
        if sz>64000000:
            temp=p.with_suffix('.part')
            with temp.open('ab') as f:
                while f.tell()<sz:
                    f.write(get(url(n,k),f.tell(),min(f.tell()+64000000,sz)))
            temp.replace(p)
        else:p.write_bytes(get(url(n,k)))
    assert p.stat().st_size==sz,k
    h=digest(p)
    if 'lfs' in info:assert h==info['lfs']['sha256'],k
    else:assert gitblob(p.read_bytes())==info['blobId'],k
    print('checked',k,sz,flush=True)
    return {'repo':n,'file':k,'bytes':sz,'sha256':h,'revision':refs[n],'git':info['blobId']}
def verify_code():
    u='https://codeload.github.com/ArcInstitute/pie/tar.gz/'+code
    tar=tarfile.open(fileobj=io.BytesIO(get(u)),mode='r:gz')
    hashes={}
    for f in tar:
        k=f.name.partition('/')[2]
        if not f.isfile() or not (k.startswith('src/') or k in ['README.md','pyproject.toml','uv.lock']):continue
        hashes[k]=sha(tar.extractfile(f).read())
        assert digest(assets/'upstream'/k)==hashes[k],k
    assert len(hashes)>50
    assert all(str(p.relative_to(assets/'upstream')) in hashes for p in (assets/'upstream/src').rglob('*.py'))
    save(ev/'code.json',{'source':u,'commit':code,'files':hashes})
def stage(s):
    jobs=[]
    if s=='base':
        verify_code()
        for n in [models,splits,sources,datasets['A']]:
            for k,info in index(n).items():
                if ((n==models and k in ['k562/'+x for x in ['best_auprc.ckpt','data_stats.json','config.yaml']])
                    or (n==splits and k.startswith('replogle_wdataset/') and '/k562/' in k)
                    or (n==sources and k.split('/')[0] in ['esm2','ncbi_text','string_space','depmap_gene_effect','context_text','perturbation_text','gene_text']
                        and k!='ncbi_text/embeddings.npy' and k.split('/')[-1] in ['offsets.npy','meta.json','embeddings.npy'])
                    or (n==datasets['A'] and k.startswith('preprocessed/'))):
                    jobs.append((n,k,info))
    else:
        n=datasets[s[0]]
        for k,info in index(n).items():
            if s=='Bmeta' and k.startswith('preprocessed/') and k.split('/')[-1] in ['meta.json','ctx_ids.npy','pert_ids.npy','ctrl_means.npy','contexts.yaml']:
                jobs.append((n,k,info))
            if s=='Blabels' and k in ['preprocessed/delta_p.npy','preprocessed/fdr.npy','preprocessed/tested.npy']:jobs.append((n,k,info))
            if s.endswith('depth') and k in ['de/K562.parquet','de/hct116.parquet','de/hek293t.parquet']:jobs.append((n,k,info))
    assert jobs
    jobs.sort(key=lambda j:(-j[2]['size'],j[1]))
    with futures.ThreadPoolExecutor(6) as pool:
        records=list(pool.map(lambda j:checkfile(*j),jobs))
    save(ev/('files_'+s+'.json'),records)
if __name__=='__main__':stage(sys.argv[1])
