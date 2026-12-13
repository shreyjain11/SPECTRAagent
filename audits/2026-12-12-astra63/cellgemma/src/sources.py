"""Pin the primary documents and verify all model files against the revision API."""
from pathlib import Path
import os, json, hashlib, subprocess, datetime, sys
ROOT=Path(__file__).resolve().parents[1]
W=Path(os.environ.get('AUDIT_WORK',ROOT.parent/'work'))
M=Path(os.getenv("MODEL_DIR",str(Path(os.getenv("TMPDIR","/tmp"))/"assets")))
E=ROOT/'evidence'
R=ROOT/'results'
D=ROOT/'design'
for p in [W,E,R,D]: p.mkdir(parents=True,exist_ok=True)
REV="6212145e0131d3744171739ea5232afc6aaa7c76"
HF="https://huggingface.co/google/cellgemma-e4b"
HFA="https://huggingface.co/api/models/google/cellgemma-e4b/revision/"+REV+"?blobs=true"
PAPER="https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf"
ARC="https://storage.googleapis.com/arc-institute-virtual-cell-atlas/virtual-cell-challenge/2025/"
DOC="https://raw.githubusercontent.com/ArcInstitute/arc-virtual-cell-atlas/main/virtual-cell-challenge/README.md"
FIG="https://api.figshare.com/v2/articles/20029387"
ZEN="https://zenodo.org/api/records/13350497"
PROTOCOL="https://spectra.yashaektefaie.com/protocol.md"
def load(f): return json.loads(Path(f).read_text())
def dump(f,x):
    f=Path(f)
    f.parent.mkdir(parents=True,exist_ok=True)
    f.write_text(json.dumps(x,indent=2,sort_keys=True,allow_nan=False)+'\n')
def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def sha(f):
    with open(f,'rb') as h: return hashlib.file_digest(h,'sha256').hexdigest()
def git(f):
    return hashlib.sha1(b"blob "+str(f.stat().st_size).encode()+b"\0"+f.read_bytes()).hexdigest()
def fetch(url,file,limit=240):
    file.parent.mkdir(parents=True,exist_ok=True)
    if not file.exists():
        tmp=file.with_suffix(file.suffix+'.part')
        subprocess.run(['curl','-fLsS','--max-time',str(limit),'--retry','2',url,'-o',tmp],check=True)
        tmp.rename(file)
    return file
def fileinfo(p):
    return dict(bytes=p.stat().st_size,sha256=sha(p))
def asset(f): return M/f if (M/f).exists() else W/'hf'/f
def verify(datasets):
    hf=load(fetch(HFA,W/'hf.json'))
    assert hf['sha']==REV and hf['id']=='google/cellgemma-e4b'
    records={}
    for i in hf["siblings"]:
        f=i["rfilename"]
        if f.startswith('.') or (f.startswith('decoders/') and f.split('/')[1] not in datasets): continue
        path=W/'card' if f=='README.md' else asset(f)
        assert path.exists() or i['size']<100000000, "Cache large files first"
        fetch(HF+'/resolve/'+REV+'/'+f,path)
        info=fileinfo(path)
        assert info['bytes']==i['size'],f
        if 'lfs' in i:
            assert i['lfs']['sha256']==info['sha256'],f
        else:
            assert git(path)==i['blobId'],f
        records[f]={**info,"authority":i.get("lfs",{}).get("sha256",i['blobId'])}
        print(f,info['bytes'],flush=True)
    assert sum('of-00003.safetensors' in f for f in records)==3
    docs={}
    for name,url in dict(report=PAPER,protocol=PROTOCOL,arc=DOC,api=HFA).items():
        p=fetch(url,W/dict(report='report.pdf',protocol='protocol.live',arc='vcc_read',api='hf.json')[name])
        docs[name]=dict(url=url,**fileinfo(p))
    assert docs['report']['sha256']=='2f2e085527f7a0a925aa0cc0222b9aecd1cfa3628cf0afda2b332fe3b2c801ff'
    for s,v in [('train','Training'),('test','Test'),('validation','Validation')]:
        url=ARC+s+'/pert_counts_'+v+'.csv'
        docs[s]=dict(url=url,**fileinfo(fetch(url,W/(s+'.csv'))))
    dump(E/'release.json',dict(revision=REV,model=HF,resolve=HF+'/resolve/'+REV+'/',files=records,documents=docs,
         api_files=[i['rfilename'] for i in hf['siblings']],method="Bytes plus LFS SHA256 or Git blob SHA1 from revision API. Loader uses local files only. Apache-2.0. No weight redistribution."))
if __name__=='__main__': verify(sys.argv[1:] or ['vcc','k562'])
