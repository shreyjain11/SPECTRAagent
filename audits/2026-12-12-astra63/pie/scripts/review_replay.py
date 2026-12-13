"""Test offline regeneration in a clean directory with no weight or data access.

Byte checks are for the recorded environment. Use compact.py and release.py
--check for numerical checks across environments.
"""
import os
import json
import shutil
import sys
import subprocess
import tempfile
import datetime as dt
from pathlib import Path
from compact import here, ev, sha

def utc():
    return dt.datetime.now(dt.timezone.utc).isoformat()

def main():
    record = dict(started_UTC=utc(),command='python scripts/review_replay.py',
                  commands=[],reproduced_sha256={},notebook_outputs={})
    files = ['results/curves_A.csv','results/curves_C.csv','evidence/decision_A.json',
             'evidence/decision_C.json'] + sorted(str(p.relative_to(here)) for p in (here/'figures').glob('*'))
    assert len(files)==10
    with tempfile.TemporaryDirectory() as tmp:
        env = dict(os.environ,PIE_WORK=str(Path(tmp)/'cache'),PIE_ASSETS=str(Path(tmp)/'empty'),
                   PYTHONDONTWRITEBYTECODE='1')
        dst = Path(tmp)/'audit'
        shutil.copytree(here,dst,ignore=shutil.ignore_patterns('__pycache__','MANIFEST.csv'))
        for file in files:
            (dst/file).unlink()
        for book in (dst/'notebooks').glob('*.ipynb'):
            book.unlink()
        for cmd in ['statistics_audit.py A','statistics_audit.py C','figures.py','notebooks.py','release.py --check']:
            record['commands'].append('python scripts/'+cmd)
            subprocess.run([sys.executable,*('scripts/'+cmd).split()],cwd=dst,env=env,check=True,timeout=300)
        for file in files:
            assert sha(dst/file)==sha(here/file), file
            record['reproduced_sha256'][file]=sha(dst/file)
        for p in sorted((dst/'notebooks').glob('*.ipynb')):
            book=json.loads(p.read_text())
            outputs=[o for c in book['cells'] for o in c.get('outputs',[])]
            record['notebook_outputs'][p.name]=dict(outputs=len(outputs), embedded_plots=sum(
                'image/png' in o.get('data',{}) for o in outputs))
            original=json.loads((here/'notebooks'/p.name).read_text())
            assert [c['source'] for c in book['cells']]==[c['source'] for c in original['cells']]
            assert [o for c in original['cells'] for o in c.get('outputs',[])]==outputs
    record['finished_UTC']=utc()
    (ev/'replay.json').write_text(json.dumps(record,indent=2)+'\n')
    print(record['notebook_outputs'])

if __name__=='__main__':
    main()
