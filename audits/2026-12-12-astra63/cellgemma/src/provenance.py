"""Check release identity, primary study catalogs, and actual splits across panels."""
from membership import *
from acquire import ZEN,BFILE
from scipy.spatial.distance import cdist
TUTORIAL='https://raw.githubusercontent.com/google-gemma/docs/13cc94d8f2be8935226d4e050dcba35b06b41374/docs/notebooks/cellgemma-inference.ipynb'
ARC_DOC='https://raw.githubusercontent.com/ArcInstitute/arc-virtual-cell-atlas/a52cb854f48eb561298167002894826ab1eac53e/virtual-cell-challenge/README.md'
BLOG='https://arcinstitute.org/news/behind-the-data-virtual-cell-challenge'
def inspect_release():
    rel=load(E/'release.json')
    urls=dict(commits='https://huggingface.co/api/models/google/cellgemma-e4b/commits/main',
      gd='https://huggingface.co/api/datasets?author=google&search=cellgemma',
      tutorial=TUTORIAL,arc_pinned=ARC_DOC,arc_blog=BLOG,fig=FIG,zen=ZEN,
      inference='https://gemma.ai/models/cellgemma/inference/',dm='https://deepmind.google/models/gemma/cellgemma/')
    web={k:dict(url=u,**fileinfo(fetch(u,W/(k+'.json' if k in ['fig','zen'] else k)))) for k,u in urls.items()}
    commits=load(W/'commits')
    match=next(t for t in commits if t['id']==REV)
    assert sha(W/'tutorial')=='a1cae04c206fdb735621d0afe1d14039dbb33823659c435a97ee4e4c17737fba'
    assert sha(W/'arc_pinned')==sha(W/'vcc_read')
    assert PAPER in (W/'dm').read_text() and HF in (W/'dm').read_text()
    assert 'Gene knockdown:' in (W/'tutorial').read_text()
    f=load(W/'fig.json')
    z=load(W/'zen.json')
    assert 'K562_gwps_raw_singlecell_01.h5ad' in [o['name'] for o in f['files']]
    b=next(o for o in z['files'] if o['key']==BFILE)
    assert '10.5281/zenodo.13350497'==z['doi']
    inventory=rel['api_files']
    dump(E/'provenance.json',dict(links=web,release_commit={k:match[k] for k in ['date','id','title']},
          revision_api=HFA,inventory_items=len(inventory),
          possible_splits=[s for s in inventory if any(t in s.lower() for t in ('split','test','train','loader','fold','metadata','predictions'))],
          named_organization_datasets=len(load(W/'gd')),source_code='Pinned README and tokenizer/model package. Google inference notebook checked. Local adaptations in src/generate.py. Release record covers exact hashes.',
          training='Authors report one joint model, synchronized holdouts (M.2.3), training-only decoders (M.1.3), global reference (M.6). VCC fixed split per A. No complete run-level loader or prior-contributor manifest in release. Effective row membership unknown.',
          access='Read-only local weights and configs first verified against upstream revision Git blobs or LFS SHA256. Uncached companion files fetched by /resolve/{revision}. Public metadata and measured count files, no credentials.',
          studies=dict(Arc=dict(url='https://arcinstitute.org/tools/virtualcellatlas',release='2025 H1 VCC',license='CC0 1.0',documentation=ARC_DOC,
                           units='One published target name, pooled cells. Exact train and test count check. Controls shared across files and partitioned once.'),
          Replogle=dict(doi=f['doi'],paper='https://doi.org/10.1016/j.cell.2022.05.013',harmonization=z['doi'],license=z['metadata']['license']['id'],
                        source='The scPerturb public single-cell K562 GWPS file, not the essential-gene screen. Original public Figshare checked as catalog and schema only.',
                        filename=b['key'],size=b['size'],md5=b['checksum'])),
          paths='File receipts in evidence/. Cache alias work/ for raw corpus and raw outputs, MODEL_DIR for supplied assets. No local infrastructure in receipts. All checks in src/.'))
def overlap(scored=False):
    x,y=eligible('A'),eligible('B')
    def used(p):
        return pd.concat([(p['q'] if rolefile(p['k'],a)==p['k'] else p['h']).iloc[ii].id for a,ii in p['roles'].items()])
    def joint(a,b):return len(set(a)&set(b))
    u,v=used(x),used(y)
    g,ia,ib=np.intersect1d(x['genes'],y['genes'],return_indices=True)
    checks=dict(shared_test=joint(x['test'],y['test']),shared_reference=joint(x['history'],y['history']),
                Atest_Bhistory=joint(x['test'],y['history']),Btest_Ahistory=joint(y['test'],x['history']),
                shared_mapped_readouts=len(g),observed_cell_id_intersection=joint(u,v),A_ids=len(u),B_ids=len(v),
                A_id_sha=wordhash(u),B_id_sha=wordhash(v),
                source_relationship='Arc H1 2025 and Replogle K562 GWPS 2022 were collected in distinct human cell lines, years and studies. The H1 pilot used related library designs and informed the published panel. Shared names and related designs limit transport to the sampled conditions. Barcodes are local to experiments.',
                collections=['A_file.json','H_file.json','B_file.json'],committed_spec=sha(D/'02-replication.md'),
                B_response_access=scored)
    assert not checks['Atest_Bhistory'] and not checks['Btest_Ahistory']
    if scored:
        assert (D/'B-gate.json').exists()
        # Condition profiles only, in common feature space. Numerical duplicate screens
        # supplement source lineage; no adjustment or sample selection from correlations.
        a=np.load(W/'A_truth.npz')['truth'][:,ia]
        b=np.load(W/'B_truth.npz')['truth'][:,ib]
        cross=1-cdist(a,b,'correlation')
        checks.update(near_duplicate_rule='Flag correlation ≥0.995 between any two aggregate measured shifts on common mapped features. Investigate, never remove based on outcome.',
                      max_cross_correlation=float(cross.max()),cross_pairs=int(cross.size),near_pairs=int((cross>=.995).sum()),
                      exact_duplicate_shift_hashes=joint([arrayhash(z) for z in a],[arrayhash(z) for z in b]))
        assert checks['near_pairs']==0
    dump(E/('independence.json' if scored else 'overlap_before.json'),checks)
    print({f:checks[f] for f in checks if type(checks[f]) in (int,float)})
def closure():
    inspect_release()
    binds={}
    for k in ('A','B'):
        if (R/f'{k}_stats.json').exists():
            audit(k,True)
            binds[k]=load(E/f'{k}_recheck.json')
            for file in (['A','H'] if k=='A' else ['B']):
                assert sha(W/(file+'.h5ad'))==load(E/(file+'_file.json'))['sha256']
    for name,rec in load(E/'release.json')['files'].items():
        assert sha(W/'card' if name=='README.md' else asset(name))==rec['sha256']
    dump(E/'split_audit.json',dict(rechecked=now(),bindings=binds,release=sha(E/'release.json'),
      rerun='python src/provenance.py closure',gate='Original provider records and source-index arrays, marker and duplicate joins, prompt regeneration, hashes for every token stream and decoded vector. See paired parity checks. Independent archive baseline uses exactly the same response rows as the axis. No training-only assertion.'))
    if 'B' in binds:overlap(True)
if __name__=='__main__':
    action=sys.argv[1]
    if action=='release':inspect_release()
    elif action=='overlap':overlap()
    elif action=='closure':closure()
