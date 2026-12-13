"""Cache the single independent genome-wide experiment file without opening outcomes."""
from common import *
import concurrent.futures,requests,time,threading
tag="gwps"
location='https://zenodo.org/api/records/7041849'
name='ReplogleWeissman2022_K562_gwps.h5ad'
u='https://zenodo.org/records/7041849/files/'+name
path=work/name
md5='13db594f8f1d2ccb88fec44a13e414dc'
size=8805466154
def main():
    meta=requests.get(location,timeout=40).json()
    rec,=[z for z in meta['files'] if z['key']==name]
    assert rec['size']==size and rec['checksum']=='md5:'+md5
    if not path.exists():
        temp=work/(name+'.part')
        if not temp.exists():
            with temp.open('wb') as f:f.truncate(size)
        mutex=threading.Lock()
        history=work/(("zenodo" if tag=="gwps" else tag)+".ranges")
        got={int(a):h for a,h in (line.split() for line in history.read_text().splitlines())} if history.exists() else {}
        def piece(a):
            b=min(a+48*2**20,size)
            if a in got:
                with temp.open('rb') as f:
                    f.seek(a)
                    if sha(f.read(b-a))==got[a]:return
            for attempt in range(6):
                try:
                    r=requests.get(u,headers={'Range':f'bytes={a}-{b-1}'},timeout=(25,150))
                    if r.status_code==429:
                        time.sleep(max(90,int(r.headers.get('Retry-After','90'))))
                        continue
                    assert r.status_code==206 and r.headers['Content-Range']==f'bytes {a}-{b-1}/{size}'
                    assert len(r.content)==b-a
                    with temp.open('r+b') as f:
                        f.seek(a);f.write(r.content)
                    with mutex:
                        with history.open('a') as f:f.write(f'{a} {sha(r.content)}\n')
                    return
                except Exception:
                    if attempt==5:raise
                    time.sleep(5*2**attempt)
            raise RuntimeError('rate limit')
        with concurrent.futures.ThreadPoolExecutor(int(os.getenv('GWPS_STREAMS','10'))) as pool:
            list(pool.map(piece,range(0,size,48*2**20)))
        with temp.open('rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==md5
        temp.replace(path)
    with path.open('rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==md5
    save(ev/(tag+"_file.json"),dict(url=u,file=name,md5=md5,sha256=digest(path),bytes=path.stat().st_size,
        doi=meta['doi'],license=meta['metadata']['license']['id'],source=location))
if __name__=='__main__':main()
