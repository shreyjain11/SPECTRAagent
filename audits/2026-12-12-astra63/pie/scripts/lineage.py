"""Metadata-only check of original study, data repository and harmonization."""
from common import *
import requests
from gwps_fetch import name
def metadata():
    record='https://api.figshare.com/v2/articles/20029387'
    original=requests.get(record,timeout=40).json()
    files={d['id']:d for d in original['files']}
    names=['K562_essential_raw_singlecell_01.h5ad','K562_gwps_raw_singlecell_01.h5ad']
    assert [files[j]['name'] for j in (35773219,35775507)]==names
    desc=original['description']
    assert 'day 8' in desc and 'day 6' in desc
    script='https://raw.githubusercontent.com/sanderlab/scPerturb/b69f72a070a92bcbaf41e7f9897b11598109ab48/dataset_processing/scripts/ReplogleWeissman2022.py'
    b=requests.get(script,timeout=40).content
    assert all(n.encode() in b for n in names)
    assert b'K562_gwps' in b and b'K562_essential' in b
    r=requests.get('https://zenodo.org/api/records/7041849',timeout=40).json()
    D=[dict(key=t['key'],size=t['size'],checksum=t['checksum']) for t in r['files']
       if t['key'] in [name,name.replace('_gwps','_essential')]]
    assert len(D)==2 and D[0]['checksum']!=D[1]['checksum']
    save(ev/'lineage.json',dict(record=record,doi=original['doi'],study='10.1016/j.cell.2022.05.013',
         original_files=[dict(id=j,name=files[j]['name'],md5=files[j]['supplied_md5'],size=files[j]['size']) for j in [35773219,35775507]],
         harmonization_script=script,script_sha256=sha(b),release=D,release_doi=r['doi'],
         note='Two original experiment files and separate export calls. Git revision documents mapping, exact historical export commit unknown. Day 6 is auxiliary for overlap checks. Only day 8 contributes replication outcomes.'))
if __name__=='__main__':metadata()
