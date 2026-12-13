"""Bounded resumable range retrieval. No response decoding or matrix reads."""
from sources import *
import time, base64, threading, requests, concurrent.futures as cf
BFILE="ReplogleWeissman2022_K562_gwps.h5ad"
MANIFEST={
    'A':(ARC+'test/adata_Test.h5ad?generation=1765905295402700',11950739168,'JMP5RQ=='),
    'H':(ARC+'train/adata_Training.h5ad?generation=1765904883947296',15482497461,'+'),
    'B':('https://zenodo.org/records/13350497/files/'+BFILE+'?download=1',8805466154,'13db594f8f1d2ccb88fec44a13e414dc')
}
def acquire(key,workers):
    url,n,checksum=MANIFEST[key]
    if key=='B':
        z=load(fetch(ZEN,W/'zen.json'))
        r=next(f for f in z['files'] if f['key']==BFILE)
        assert r['size']==n and r['checksum']=='md5:'+checksum
    else:
        a='train' if key=='H' else 'test'
        r=load(fetch('https://storage.googleapis.com/storage/v1/b/arc-institute-virtual-cell-atlas/o?prefix=virtual-cell-challenge/2025/'+a+'/',W/(a+'.json')))['items'][0]
        assert r['generation'] in url and int(r['size'])==n
        checksum=r['crc32c']
    path=W/(key+'.h5ad')
    path.touch(exist_ok=True)
    start=path.stat().st_size
    block=64*2**20
    if start<n:
        log=W/(key+'.ranges.json')
        ranges=load(log) if log.exists() else dict(offset=start,done=[])
        dump(log,ranges)
        lock=threading.Lock()
        first=ranges['offset']
        t=time.monotonic()
        def one(x):
            y=min(n,x+block)
            if x in ranges['done']:return
            for attempt in range(4):
                try:
                    with requests.get(url,headers={'Range':f'bytes={x}-{y-1}'},stream=True,timeout=(20,100)) as r:
                        r.raise_for_status()
                        assert r.status_code==206 and r.headers['Content-Range']==f'bytes {x}-{y-1}/{n}',(r.status_code,r.headers.get('Content-Range'))
                        with open(path,'r+b') as f:
                            f.seek(x)
                            for z in r.iter_content(1024**2): f.write(z)
                            assert f.tell()==y
                    with lock:
                        ranges['done'].append(x)
                        dump(log,ranges)
                        if len(ranges['done'])%8==1:print(key,len(ranges['done']),round(time.monotonic()-t),flush=True)
                    return
                except Exception as e:
                    print(key,x,str(e)[:150],flush=True)
                    if attempt==3:raise
                    time.sleep(4*(attempt+1))
        with cf.ThreadPoolExecutor(workers) as pool:list(pool.map(one,range(first,n,block)))
    assert path.stat().st_size==n
    if key=='B':
        with path.open('rb') as f:computed=hashlib.file_digest(f,'md5').hexdigest()
    else:
        import google_crc32c
        c=google_crc32c.Checksum()
        with path.open("rb") as f:
            for blob in iter(lambda:f.read(2**23),b''):c.update(blob)
        computed=base64.b64encode(c.digest()).decode()
    assert computed==checksum,(key,computed,checksum)
    dump(E/(key+'_file.json'),dict(url=url,**fileinfo(path),retrieved=now(),provider_checksum=checksum,
          license='CC BY 4.0' if key=='B' else 'CC0 1.0'))
    print(key,'verified')
if __name__=='__main__':acquire(sys.argv[1],int(sys.argv[2]))
