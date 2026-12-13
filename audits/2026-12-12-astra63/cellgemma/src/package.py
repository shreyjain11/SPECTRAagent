"""Build a portable archive, excluding all third-party observations and local caches."""
from pathlib import Path
import csv,gzip,zipfile,json,hashlib,re
ROOT=Path(__file__).resolve().parents[1]
def record(p):
    item={'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
    if '.csv' in p.suffixes:
        with (gzip.open if p.suffix=='.gz' else open)(p,'rt',encoding='utf-8') as h:
            item['rows']=sum(1 for _ in csv.reader(h))-1
    return item
def files():
    for p in sorted(ROOT.rglob('*')):
        if p.is_dir() or p.name=='checksums.json' or any(x.startswith('.') or x=='__pycache__' for x in p.relative_to(ROOT).parts):continue
        assert not p.is_symlink()
        assert p.suffix in ('.py','.md','.json','.txt','.csv','.ipynb','.gz','.npz','.sh','.png','.svg'),p.name
        if p.suffix not in ('.gz','.npz','.png'):
            s=p.read_text()
            assert not re.search(r'/(?:Users|home)/[^\s/]+/|\b(?:ghp_|hf_)[A-Za-z0-9]{25,}|Bearer [\w.=-]{16,}|-----BEGIN [A-Z ]*PRIVATE KEY-----',s),p.name
        if p.suffix=='.ipynb':
            doc=json.loads(s)
            assert all(c['execution_count'] is not None for c in doc['cells'] if c['cell_type']=='code')
            assert not any(o.get('output_type')=='error' for c in doc['cells'] for o in c.get('outputs',[]))
        yield p
def build():
    assert all((ROOT/n).exists() for n in ('README.md','REPORT.md','finish_review.md','01-evidence.ipynb','02-accuracy.ipynb','ledger.csv'))
    paths=list(files())
    rec={str(p.relative_to(ROOT)):record(p) for p in paths}
    m=ROOT/'checksums.json'
    m.write_text(json.dumps(rec,indent=2,sort_keys=True)+'\n')
    archive=ROOT.parent/'cellgemma-audit.zip'
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=8) as z:
        for p in [*paths,m]:
            z.writestr('audit/'+str(p.relative_to(ROOT)),p.read_bytes())
    with zipfile.ZipFile(archive) as z:assert z.testzip() is None
    checksum=record(archive)
    archive.with_suffix('.zip.sha256').write_text(checksum['sha256']+'  '+archive.name+'\n')
    print(len(paths)+1,'files',checksum)
if __name__=='__main__':build()
