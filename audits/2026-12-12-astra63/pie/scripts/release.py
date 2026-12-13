"""Validate compact artifacts and package only the auditable public subset."""
from pathlib import Path
import csv,io,json,hashlib,zipfile,re,sys
from compact import verify,compute,here,read,ev,res,sha
import numpy as np, pandas as pd,nbformat
def contents():
    return (p for p in here.rglob('*') if p.is_file() and '__pycache__' not in p.parts
            and p.name!='.DS_Store' and '.ipynb_checkpoints' not in p.parts)
def validate():
    for panel in ['A','B','C']:
        print(verify(panel))
        if panel=='B':
            assert not (res/'scores_B.csv').exists()
            assert not (ev/'inference_B.json').exists()
            continue
        for axis in ['agreement','basal']:compute(panel,axis)
        a=read(ev/f'inference_{panel}.json')
        assert a['coverage']['context_text']==a['rows']
        s=pd.read_csv(res/f'scores_{panel}.csv',dtype={'unit':str})
        t=pd.read_csv(res/f'prospective_{panel}.csv',dtype={'unit':str})
        assert s.unit.is_unique and set(s[s.n_donor>1].unit)==set(t.unit)
        assert np.isfinite(s.pie).all() and s.pie.abs().max()<=1 and s['mean'].abs().max()<=1
        z=s.merge(t[['unit','agreement5','agreement10','basal5','basal10']],on='unit')
        c=pd.read_csv(res/f'curves_{panel}.csv')
        assert not c.duplicated(['axis','level','resolution','measure']).any()
        for row in c.itertuples():
            subset=z[z[row.axis+str(row.resolution)]==row.level]
            assert len(subset)==row.unit_count==row.conditions
            assert abs(subset[row.axis].round(3).mean()-row.similarity)<1e-9
            x=subset[row.measure].dropna()
            assert len(x)==row.n
            if len(x)>=2:
                m,se=x.mean(),x.sem()
                half=1.959963984540054*se
                assert np.allclose([row.estimate,row.se,row.lower,row.upper],[m,se,m-half,m+half],atol=1e-9,rtol=0)
    for path,h in read(ev/'repair_plan.json')['sha256'].items():assert sha(here/path)==h,path
    for basename in ['accuracy','paired_and_error','basal_match']:
        b=here/'figures'/basename
        assert b.with_suffix('.png').read_bytes()[:8]==b'\x89PNG\r\n\x1a\n'
        assert '<svg' in b.with_suffix('.svg').read_text()
    books=list(here.glob('notebooks/*.ipynb'))
    assert len(books)==2
    for f in books:
        nb=nbformat.read(f,4)
        nbformat.validate(nb)
        cells=[c for c in nb.cells if c.cell_type=='code']
        assert all(c.execution_count for c in cells)
        assert all(o.output_type!='error' for c in cells for o in c.outputs)
        assert any('image/png' in o.get('data',{}) for c in cells for o in c.outputs)
    for f in contents():
        if f.suffix=='.png':continue
        assert f.suffix in ['.md','.py','.ipynb','.json','.csv','.txt','.sh','.svg'],str(f)
        if f.name==Path(__file__).name:continue
        txt=f.read_text()
        assert not re.search(r'(/Users/|/home/|/private/|/tmp/[^\s]+/|ssh_target|spark-[a-z0-9]|hf_[A-Za-z0-9]{20,}|Bearer [A-Za-z0-9])',txt),f.name
def package():
    validate()
    for f in ['README.md','REPORT.md','LEDGER.md','finish_review.md','provenance.json','environment.json',
              'evidence/finish_checks.json','evidence/barcodes.json','evidence/replay.json']:
        assert (here/f).stat().st_size>120
    for doc in here.glob('*.md'):
        for href in re.findall(r'\]\(([^)]+)\)',doc.read_text()):
            if not href.startswith(('https:','http:')):
                assert (doc.parent/href).is_file(),(doc.name,href)
    paths=sorted(p for p in contents() if p.name!='MANIFEST.csv')
    manifest=here/'MANIFEST.csv'
    with manifest.open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['file','bytes','data_rows','sha256'])
        for p in paths:
            n=''
            if p.suffix=='.csv':
                with p.open(newline='') as fd:n=sum(1 for _ in csv.reader(fd))-1
            elif p.suffix=='.json':
                data=read(p)
                if isinstance(data,list):n=len(data)
            w.writerow([str(p.relative_to(here)),p.stat().st_size,n,sha(p)])
    target=here.parent/'pie-audit.zip'
    with zipfile.ZipFile(target,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for p in paths+[manifest]:
            key='audit/'+str(p.relative_to(here))
            item=zipfile.ZipInfo(key,(2026,12,13,0,0,0))
            item.external_attr=0o644<<16
            z.writestr(item,p.read_bytes(),compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)
    with zipfile.ZipFile(target) as z:
        assert z.testzip() is None
        for row in csv.DictReader(io.StringIO(z.read('audit/MANIFEST.csv').decode())):
            assert hashlib.sha256(z.read('audit/'+row['file'])).hexdigest()==row['sha256']
    (here.parent/'pie-audit.zip.sha256').write_text(sha(target)+'  '+target.name+'\n')
    print(len(paths)+1,'verified files',target.stat().st_size,'archive bytes',sha(target))
if __name__=='__main__':
    if '--check' in sys.argv:validate()
    else:package()
