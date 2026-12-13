"""Exercise an extracted copy in isolation, without downloads or access to large inputs."""
from pathlib import Path
from datetime import datetime,timezone
import csv, hashlib, json, os, re, subprocess, sys, tempfile, zipfile
def ts():return datetime.now(timezone.utc).isoformat(timespec='seconds')
def clean(archive):
    report=dict(start=ts())
    with tempfile.TemporaryDirectory() as folder:
        d=Path(folder)/'audit'
        with zipfile.ZipFile(archive) as z:
            assert all(n.startswith('audit/') and '..' not in Path(n).parts for n in z.namelist())
            assert z.testzip() is None
            z.extractall(folder)
        files=json.loads((d/'checksums.json').read_text())
        report['manifested']=len(files)
        for name,item in files.items():
            p=d/name
            assert p.is_file() and p.stat().st_size==item['bytes']
            assert hashlib.sha256(p.read_bytes()).hexdigest()==item['sha256']
            if p.suffix=='.md':
                for link in re.findall(r'\]\(([^)]+)\)',p.read_text()):
                    if not link.startswith(('https:', 'http:', '#')):
                        assert (p.parent/link.split('#')[0]).exists(),(name,link)
            if p.suffix in ['.py','.ipynb','.txt','.md','.csv','.json','.svg']:
                s=p.read_text()
                assert not re.search(r'/(?:tmp|private/var|private/tmp|Users|home)/[^\s/]+/|[a-zA-Z0-9]{20,}:[A-Za-z0-9_-]{30,}|"(ssh_target|control_socket|gpu_lock)"\s*:|X-(Amz|Goog)-Signature=',s),name
        env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',HF_HUB_OFFLINE='1',MPLCONFIGDIR=folder+'/mpl')
        for key in ['AUDIT_WORK','MODEL_DIR','PYTHONPATH']:env.pop(key,None)
        for module in ['recheck','decoded','review','plots','notebooks']:
            proc=subprocess.run([sys.executable,'src/'+module+'.py'],cwd=d,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=250)
            if proc.returncode:
                print(proc.stdout[-2500:]);raise RuntimeError(module)
            print(module,'verified',flush=True)
        report['regenerated']={}
        for p in (d/'figures').glob('*'):
            a=hashlib.sha256(p.read_bytes()).hexdigest()
            report['regenerated'][p.name]=a==files[str(p.relative_to(d))]['sha256']
        assert len(report['regenerated'])==10 and all(report['regenerated'].values())
        report['executed_notebooks']=[]
        for p in sorted(d.glob('*.ipynb')):
            cells=json.loads(p.read_text())['cells']
            visible=sum('image/png' in v.get('data',{}) for c in cells for v in c.get('outputs',[]))
            assert visible>0
            report['executed_notebooks'].append(dict(file=p.name,figures=visible,cells=len(cells)))
    report['finish']=ts()
    print(json.dumps(report,indent=2))
if __name__=='__main__':clean(Path(sys.argv[1]).resolve())
