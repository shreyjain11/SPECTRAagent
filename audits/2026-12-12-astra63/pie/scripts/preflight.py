"""Cross-check every C input against the original fitted split, before and after evaluation."""
from common import *
from binding import get_model,check,query_path,controls_dir
from pie.data.preprocessed import PreprocessedMeta, write_preprocessed
from collections import Counter
import sys, pandas as pd
def confirm(final=False):
    # Reconstruct the same checkpoint, sampler, disjoint splits and actual stored donors again.
    base=check('A',final=final)
    model,record=get_model()
    m=read(dirs['C']/'meta.json')
    assert m['context_to_id']=={'k562':0} and m['dataset']=='gwps'
    assert m['pert_kind']=='gene'
    for name,h in m['array_sha256'].items():assert digest(dirs['C']/name)==h
    tr=read(sp/'train.json');va=read(sp/'val.json')
    train={(k.split('.')[1],v) for k,vs in tr.items() for v in vs}
    val={(k.split('.')[1],v) for k,vs in va.items() for v in vs}
    testnames=set(read(sp/'test.json')['replogle.k562'])
    assert all(c!='k562' for c,p in train|val)
    meta=read(dirs['A']/'meta.json');all_a=keys('A');all_c=keys('C')
    assert len(all_c)==len(set(all_c))==m['num_rows']
    assert len(set(m['genes']))==len(m['genes'])>4000
    assert [g for g in meta['genes'] if g in set_c]==m['genes'] if (set_c:=set(m['genes'])) else False
    counts=read(work/'C_counts.json')
    assert {g for _,g in all_c}==set(counts)
    # Derive all permissible sources before comparing with the metadata-selected candidates.
    refs={}
    for j,(c,p) in enumerate(all_a):
        if (c,p) in train:refs.setdefault(p,[]).append(j)
    assert sum(map(len,refs.values()))==base['verified_actual_evidence_donors']==len(train)
    groups=read(ev/'C_controls.json')
    assert groups['count_map_sha']==digest(work/'C_counts.json')
    assert groups['source_file']==read(ev/'gwps_file.json')['sha256']
    controls=load('C','ctrl_means')
    assert np.isfinite(controls).all() and (controls>=0).all() and len(controls)==1
    # Private controls-only view. Metadata and cell ordinals are independently regenerated on closure.
    view=PreprocessedMeta.model_validate(dict(m,num_rows=0,num_perts=0,controls_only=True,
        pert_to_id={},pert_ensembl={},array_sha256={}))
    write_preprocessed(controls_dir('C'),view,{'ctrl_means.npy':controls},overwrite=True)
    use=[i for i,(c,p) in enumerate(all_c) if counts[p]>=30 and len(refs.get(p,[]))>=2]
    wanted=sorted(use,key=lambda j:sid(all_c[j][1]))
    symbols=[all_c[j][1] for j in wanted]
    assert len(set(symbols))==len(symbols)==len({sid(p) for p in symbols})>0
    mapping=[];all_links=[]
    for i,p in zip(wanted,symbols,strict=True):
        c=all_c[i][0]
        assert c=='k562' and (c,p) not in train|val
        idx=refs[p]
        assert any(all_a[j][0] in {'jurkat','hepg2'} for j in idx)
        assert all(all_a[j][1]==p for j in idx)
        assert len({all_a[j][0] for j in idx})==len(idx)
        all_links.extend(all_a[j] for j in idx)
        mapping.append(dict(unit=sid(p),line=c,row=i,sources=idx,control_row=0))
    unresolved=sum(k not in train for k in all_links)
    excluded=sum(k in val or k[0]=='k562' for k in all_links)
    assert all_links and unresolved==excluded==0
    f=ev/'join_C.json'
    if f.exists():assert read(f)==mapping
    else:save(f,mapping)
    save(query_path('C'),{'gwps.k562':symbols})
    record.update(command='python scripts/preflight.py'+(' final' if final else ''),train_sha256=digest(sp/'train.json'),
        evidence_key=model.stats.evidence_key,query_hash=digest(query_path('C')),join_sha256=digest(f),
        verified_actual_evidence_donors=len(train),baseline_and_proxy_links=len(all_links),
        source_rows_by_context=dict(Counter(c for c,p in all_links)),unmatched_source_links=unresolved,
        ambiguous_source_rows=len(all_a)-len(set(all_a)),heldout_source_links=excluded,query_genes=len(m['genes']),
        release_conditions=len(all_c),query_rows=len(mapping),perturbations=len(symbols),shared_with_A=len(set(symbols)&testnames),
        outside_scored_A=len(set(symbols)-testnames),shared_with_A_eligible=len(set(symbols)&set(pd.read_csv(res/'prospective_A.csv',dtype={'unit':str}).unit.map({sid(p):p for p in testnames}))),
        controls=groups['control_n'],screen_revision=read(ev/'gwps_file.json'),metadata=digest(dirs['C']/'meta.json'),
        training_universe='Exactly as independently reconstructed in split_audit_A. No K562 or external GWPS training or validation rows.',
        roles=base['roles'],counts_by_donor_number={j:sum(len(refs.get(p,[]))==j for c,p in all_c) for j in range(4)},
        under_30_multi=sum(counts[p]<30 and len(refs.get(p,[]))>=2 for c,p in all_c),candidate_cells=sum(counts[p] for p in symbols))
    if final:
        from inference import verify_outputs
        verify_outputs('C',record,mapping,m['genes'])
    save(ev/('split_audit_C_final.json' if final else 'split_audit_C.json'),record)
    print('C',len(all_c),len(symbols),len(all_links))
if __name__=='__main__':confirm('final' in sys.argv)
