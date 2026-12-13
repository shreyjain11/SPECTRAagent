"""Read HDF5 structural metadata only via seekable byte ranges."""
import io, requests, h5py
from functools import lru_cache
from sources import ARC
class Range(io.RawIOBase):
    unit=262144
    def __init__(self,url,n):
        self.url,self.n,self.pos,self.traffic=url,n,0,0
        self.s=requests.Session()
    def seek(self,x,w=0):
        self.pos=[0,self.pos,self.n][w]+x
        return self.pos
    def tell(self): return self.pos
    @lru_cache(maxsize=128)
    def get(self,i):
        i*=self.unit
        z=self.s.get(self.url,headers={'Range':f'bytes={i}-{i+self.unit-1}'},timeout=45)
        assert z.status_code==206 and z.headers['Content-Range'].startswith(f'bytes {i}-'),z.status_code
        self.traffic+=len(z.content)
        assert self.traffic<32*2**20
        return z.content
    def readinto(self,b):
        i=self.pos; j=min(i+len(b),self.n)
        if j<=i: return 0
        v=b''.join(self.get(k) for k in range(i//self.unit,(j-1)//self.unit+1))
        b[:j-i]=v[i%self.unit:i%self.unit+j-i]
        self.pos=j
        return j-i
if __name__=="__main__":
    for name,n in [('test/adata_Test.h5ad',11950739168),('train/adata_Training.h5ad',15482497461)]:
        stream=Range(ARC+name,n)
        with h5py.File(stream,'r') as f:
            print(name,list(f))
            for k in ['obs','var','X','layers']:
                if k in f:
                    x=f[k]
                    print(k,list(x.keys()) if hasattr(x,'keys') else x.shape,dict(x.attrs))
            for k in ['X/data','X/indices','X/indptr']:
                if k in f:print(k,f[k].dtype,f[k].shape,f[k].chunks,f[k].id.get_offset())
            if 'obs/target_gene/categories' in f:
                c=f['obs/target_gene/categories'].asstr()[:]
                print(len(c),[i for i in c if i.lower().startswith(('non','ctrl','control'))])
        print(stream.traffic)

