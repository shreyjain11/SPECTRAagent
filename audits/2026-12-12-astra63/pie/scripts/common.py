"""Paths and immutable identities. Invoke from the audit directory."""
import os, json, hashlib, datetime
from pathlib import Path
import numpy as np

root=Path(__file__).resolve().parents[1]
work=Path(os.environ.get("PIE_WORK",root.parent/"cache")).resolve()
assets=Path(os.environ.get("PIE_ASSETS",Path(os.environ.get("TMPDIR","/tmp"))/"assets"))
code='e6eae9f78a05961edd6e090183e3bccb15950e8c'
models='PIE_replogle_wdataset'
sources='PIE_sources'
splits='PIE_splits'
datasets={'A':'PIE_replogle_nadig_essential','B':'PIE_x_atlas_orion'}
refs={models:'055c7a2cabdaff5659121c64fa2b609c231fc5be',
      sources:'cb1aaa4e7655605bdc70a9bd77bbd62016b8c7d7',
      splits:'396ab9563175ee887750c9eed7ccaea6f5fdbf50',
      datasets['A']:'20c9faef76fc96fdc809871340bd93499413dfe7',
      datasets['B']:'abfa3da0f3bb98c9df9c90082386ed0c7c9282d3'}
dirs={k:work/v/'preprocessed' for k,v in datasets.items()}
fold='replogle_wdataset/unseen_ctx/k562'
sp=work/splits/fold
ev=root/'evidence'
res=root/'results'
for p in [work,ev,res,root/'figures',root/'notebooks']:p.mkdir(exist_ok=True,parents=True)
os.environ.update(PIE_DATA_ROOT=str(work),PIE_RUNS_ROOT=str(work/'runs'),PIE_CACHE_DIR=str(work/'aux'),
                  CUBLAS_WORKSPACE_CONFIG=':4096:8')
def digest(f):
    with Path(f).open('rb') as fd:return hashlib.file_digest(fd,'sha256').hexdigest()
def sha(b):return hashlib.sha256(b).hexdigest()
def gitblob(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def read(p):return json.loads(Path(p).read_text())
def save(p,data):
    Path(p).write_text(json.dumps(data,indent=2,sort_keys=True,allow_nan=False,
                                 default=lambda x:x.item())+'\n')
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def load(panel,name):
    return np.load(dirs[panel]/(name+'.npy'),mmap_mode='r')
def keys(panel):
    m=read(dirs[panel]/'meta.json')
    return [
        (c,p) for c,p in zip(*[np.array(sorted(m[k+'_to_id'],key=m[k+'_to_id'].get))[load(panel,idx+'_ids')]
        for k,idx in [('context','ctx'),('pert','pert')]],strict=True)]
def sid(p):return sha(('PIE audit | '+p).encode())[:16]
def stamp(name,files,detail):
    doc={'UTC':now(),'description':detail,'sha256':{str(p.relative_to(root)):digest(p) for p in files}}
    dest=ev/(name+'.json')
    if dest.exists():assert read(dest)['sha256']==doc['sha256'],name
    else:save(dest,doc)

# Pre-scoring replacement panel. Derived pseudo-bulks are private cache files.
datasets['C']='ReplogleWeissman2022_K562_gwps'
dirs['C']=work/datasets['C']/'preprocessed'
