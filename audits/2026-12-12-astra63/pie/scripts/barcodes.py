"""Resolve reused HDF5 cell indices for the exact day-8 assessment population.

Compare raw counts on shared genes for each candidate match. Never export
individual identifiers or cells. This check does not change the study frame.
"""
import h5py
import numpy as np
from common import work, ev, dirs, now, read, sid, save, digest

def metadata(f):
    obs = f['obs']
    keys = obs[obs.attrs['_index']][:]
    mapping = {v:i for i,v in enumerate(keys)}
    assert len(keys) == len(mapping)
    labels = obs['perturbation/categories'].asstr()[:]
    codes = obs['perturbation/codes'][:]
    return mapping, labels[codes]

def rows(f, ix, axis):
    col = dict(zip(f['var/gene_name'].asstr()[:], range(f['X'].shape[1]), strict=True))
    order = [col[g] for g in axis]
    # Read only the cells with matching indices, then align expression axes.
    idx = np.argsort(ix)
    return f['X'][ix[idx],:][:,order][np.argsort(idx)].astype('float64')

def compare(x,y):
    return np.einsum('ij,ij->i', x, y) / (np.linalg.norm(x, axis=1) * np.linalg.norm(y, axis=1))

def normalized(x):
    return np.log1p(10000*x/x.sum(1,keepdims=True))

def run():
    report = dict(command='python scripts/barcodes.py',started_UTC=now())
    tags = ['essential','gwps']
    paths = [work/f'ReplogleWeissman2022_K562_{t}.h5ad' for t in tags]
    for tag,path in zip(tags,paths,strict=True):
        assert digest(path) == read(ev/f'{tag}_file.json')['sha256']
    units = {q['unit'] for q in read(ev/'join_C.json')}
    axis = read(dirs['C']/'meta.json')['genes']
    with h5py.File(paths[0]) as a, h5py.File(paths[1]) as c:
        ix_a, labels_a = metadata(a)
        ix_c, labels_c = metadata(c)
        shared = set(ix_a) & set(ix_c)
        relevant = sorted(key for key in shared
                          if labels_c[ix_c[key]]=='control' or sid(labels_c[ix_c[key]]) in units)
        assert len(relevant) == read(ev/'finish_checks.json')['C']['raw']['reused_index_strings']
        pos_a = np.array([ix_a[v] for v in relevant])
        pos_c = np.array([ix_c[v] for v in relevant])
        report.update(genes=len(axis),shared_in_full_files=len(shared),shared_in_day8_analysis=len(relevant),
                      shared_day8_controls=(labels_c[pos_c]=='control').sum(),
                      shared_state=(labels_c[pos_c]==labels_a[pos_a]).sum())
        x = rows(a,pos_a,axis)
        y = rows(c,pos_c,axis)
        report['exact_count_profiles'] = int(np.all(x==y,axis=1).sum())
        for k,s in [('raw',compare(x,y)), ('log_cp10k',compare(normalized(x),normalized(y)))]:
            report[k] = dict(minimum=s.min(),median=np.median(s),maximum=s.max(),cosine_ge_9999=(s>=.9999).sum())
            assert np.isfinite(s).all() and max(s) < .9999
    report['finished_UTC'] = now()
    save(ev/'barcodes.json',report)
    print(report)

if __name__=='__main__':
    run()
