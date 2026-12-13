"""Independent finish check using private primary files. No fitting or new tests.

Run from a full replay after preflight.py final. This path uses raw cell and
split IDs, recalculates means in double precision, and reconstructs both
features and headline scores without the original panel or score functions.
Only aggregate validation evidence is exported.
"""
import collections
import hashlib
import h5py
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from common import work, ev, res, dirs, sp, read, digest, load, sid, now, save


def extract_train():
    meta = read(dirs['A'] / 'meta.json')
    for name in ('ctx_ids', 'pert_ids', 'ctrl_means', 'delta_p'):
        filename = name + '.npy'
        assert digest(dirs['A'] / filename) == meta['array_sha256'][filename]
    names = {i: c for c, i in meta['context_to_id'].items()}
    units = {i: p for p, i in meta['pert_to_id'].items()}
    pairs = [(names[i], units[j]) for i, j in zip(load('A', 'ctx_ids'), load('A', 'pert_ids'), strict=True)]
    ix = {pair: i for i, pair in enumerate(pairs)}
    assert len(ix) == len(pairs) == meta['num_rows']
    sources = collections.defaultdict(list)
    for line, items in read(sp / 'train.json').items():
        c = line.removeprefix('replogle.')
        assert c in {'hepg2', 'jurkat', 'rpe1'}
        for p in items:
            sources[p].append(ix[c, p])
    flat = [j for group in sources.values() for j in group]
    assert len(flat) == len(set(flat)) == 2603
    return meta, pairs, ix, sources


def raw_data(tag, pool, meta, a_set, old_ids, old_prints):
    path = work / f'ReplogleWeissman2022_K562_{tag}.h5ad'
    assert digest(path) == read(ev / f'{tag}_file.json')['sha256']
    with h5py.File(path) as f:
        obs = f['obs']
        ids = obs[obs.attrs['_index']][:]
        unique = set(ids)
        assert len(ids) == len(unique) == len(f['X'])
        labels = obs['perturbation/categories'].asstr()[:].tolist()
        codes = obs['perturbation/codes'][:].astype(int)
        assert len(set(labels)) == len(labels) and codes.min() == 0
        totals = dict(zip(labels, np.bincount(codes), strict=True))
        controls = totals.pop('control')
        if tag == 'essential':
            assert a_set.issubset(totals)
            keep = a_set
        else:
            keep = {p for p, n in totals.items() if len(pool.get(p, ())) >= 2 and n >= 30}
        names = sorted(keep, key=sid)
        g = f['var/gene_name'].asstr()[:]
        col = {v: i for i, v in enumerate(g)}
        assert len(col) == len(g)
        genes = [v for v in meta['genes'] if v in col]
        cols = [col[v] for v in genes]
        common = read(dirs['C'] / 'meta.json')['genes']
        if tag == 'gwps':
            assert genes == common
        shared = [col[v] for v in common]
        groups = {p: i for i, p in enumerate(names + ['control'])}
        row = np.array([groups.get(name, -1) for name in labels])[codes]
        used = row >= 0
        sizes = np.bincount(row[used])
        assert sizes.tolist() == [totals[p] for p in names] + [controls]
        sums = np.zeros((len(groups), len(cols)))
        prints = set()
        collisions = []
        cross = 0
        stride = f['X'].chunks[0]
        for i in range(0, len(ids), stride):
            j = min(i + stride, len(ids))
            # All day-6 cells, and every cell entering the day-8 analysis.
            v = np.arange(i, j)
            if tag == 'gwps':
                v = v[used[v]]
            if not len(v):
                continue
            x = f['X'][i:j][v-i]
            assert x.min() >= 0 and x.max() < 65536 and np.array_equal(x, x.astype('<u2'))
            fingerprints = [hashlib.sha256(z).digest() for z in np.ascontiguousarray(x[:, shared], '<u2')]
            prints.update(fingerprints)
            cross += sum(z in old_prints for z in fingerprints)
            # A matching barcode string across independent libraries is not
            # a cell match. Also compare the vectors of all such occurrences.
            collisions.extend(ids[v][[k in old_ids for k in ids[v]]].tolist())
            take = used[v]
            y = x[take][:, cols].astype(float)
            y = np.log1p(y * 10000 / y.sum(axis=1, keepdims=True))
            idx = row[v[take]]
            np.add.at(sums, idx, y)
        mean = sums / sizes[:, None]
        change = mean[:-1] - mean[-1]
        assert cross == 0 and (sizes > 0).all()
        report = dict(release_cells=len(ids), unique_index=len(unique), release_groups=len(totals),
                      shared_with_A=len(a_set & set(names)), shared_genes=len(shared),
                      groups_checked=len(names), controls=controls, response_cells=sizes[:-1].sum(),
                      unique_fingerprints=len(prints), compared=len(codes) if tag=='essential' else sizes.sum(),
                      cross_screen_fingerprint_matches=cross, reused_index_strings=len(collisions),
                      release_groups_with_multiple_donors=sum(len(pool.get(p, ())) >= 2 for p in totals))
        assert len(prints) == report['compared']
        if tag == 'gwps':
            report['cross_screen_index_overlap_all'] = len(old_ids & unique)
            report['missing_in_A'] = len(keep - a_set)
            report['controls_max_abs_diff'] = np.abs(mean[-1] - load('C', 'ctrl_means')[0]).max()
            with np.load(work / 'day8_outcomes.npz') as stored:
                assert list(stored['unit']) == [sid(p) for p in names]
                assert np.array_equal(stored['count'], sizes[:-1])
                report['max_abs_difference_double'] = np.abs(stored['delta'] - change).max()
                assert max(report['controls_max_abs_diff'], report['max_abs_difference_double']) < 1e-5
        print(tag, report, flush=True)
        return report, prints, unique, names, genes, change


def cosine(x, y):
    den = np.linalg.norm(x) * np.linalg.norm(y)
    return x @ y / den if den else 0.


def verify_panel(panel, meta, pairs, ix, pool, names, genes, change):
    t = read(dirs[panel] / 'meta.json')
    k = t['context_to_id']['k562']
    ctrl = load(panel, 'ctrl_means')[k].astype(float)
    assert digest(work / f'prediction_{panel}.npz') == read(ev / f'inference_{panel}.json')['sha256']
    with np.load(work / f'prediction_{panel}.npz') as pred:
        assert list(pred['unit']) == [sid(p) for p in names] and set(pred['line']) == {'k562'}
        assert list(pred['genes']) == t['genes']
        predictions = pred['delta'].astype(float)
    positions = {g: i for i, g in enumerate(meta['genes'])}
    cols = [positions[g] for g in t['genes']]
    raw_cols = [positions[g] for g in genes]
    control = load('A', 'ctrl_means')[:, cols].astype(float)
    train = load('A', 'delta_p')
    base = np.load(work / f'mean_{panel}.npy', mmap_mode='r')
    if panel == 'C':
        with np.load(work / 'day8_outcomes.npz') as f:
            outcomes = f['delta']
    joins = read(ev / f'join_{panel}.json')
    saved = pd.read_csv(res / f'scores_{panel}.csv', dtype={'unit':str}).set_index('unit')
    assert len(saved) == len(joins) == len(names) == len(base) == len(predictions)
    errors = collections.defaultdict(list)
    raw_match = []
    n = 0
    for i, p in enumerate(names):
        unit = sid(p)
        src = sorted(pool[p])
        r = joins[i]
        assert src and src == sorted(r['sources']) and r['unit'] == unit and r['control_row'] == k
        assert r['line'] == 'k562'
        n += len(src)
        if panel == 'A':
            assert ix['k562', p] == r['row']
            truth = train[ix['k562', p]].astype(float)
            raw_match.append(cosine(truth[raw_cols], change[i]))
        else:
            assert t['pert_to_id'][p] == r['row']
            truth = outcomes[i].copy()
        x = train[src][:, cols].astype(float)
        c = control[[meta['context_to_id'][pairs[j][0]] for j in src]]
        pp = predictions[i]
        out = saved.loc[unit]
        if p in t['genes']:
            own = t['genes'].index(p)
            pp[own] = truth[own] = 0
            x[:, own] = 0
            if len(src) > 1:
                ratio = (c[:, own]+.01)/(ctrl[own]+.01)
                errors['basal'].append(abs(out.basal - np.minimum(ratio, 1/ratio).mean()))
        est = x.mean(axis=0)
        assert np.array_equal(est, base[i])
        if len(src) > 1:
            weighted = x * np.clip(np.sqrt((ctrl+.01)/(c+.01)), .5, 2)
            agreement = np.mean([cosine(xx, np.delete(weighted, j, axis=0).mean(axis=0))
                                 for j, xx in enumerate(x)])
            errors['agreement'].append(abs(out.agreement - agreement))
        errors['pie'].append(abs(out.pie - cosine(pp, truth)))
        errors['mean'].append(abs(out['mean'] - cosine(est, truth)))
    answer = dict(reconstructed_rows=len(names), training_links=n, verified_baseline_vectors=len(base),
                  checks={k: len(v) for k, v in errors.items()},
                  max_absolute_error={k: np.max(v) for k, v in errors.items()})
    assert max(answer['max_absolute_error'].values()) < 1e-9
    if raw_match:
        answer['day6_raw_vs_official_cosine_min_median_max'] = np.quantile(raw_match,[0,.5,1]).tolist()
    return answer


def overlap(meta, pairs):
    with np.load(work / 'day8_outcomes.npz') as f:
        day8 = f['delta']
    order = {g:i for i,g in enumerate(meta['genes'])}
    col = [order[g] for g in read(dirs['C'] / 'meta.json')['genes']]
    stored = read(ev / 'measurement_overlap.json')
    result = {}
    for context in sorted({c for c,p in pairs}):
        subset = [i for i,(c,p) in enumerate(pairs) if c == context]
        a = load('A', 'delta_p')[subset][:,col].astype(float)
        test = {}
        for mode in ['raw', 'centered']:
            x, y = (a, day8) if mode == 'raw' else (a-a.mean(0), day8-day8.mean(0))
            dist = cdist(x, y, 'cosine')
            assert np.isfinite(dist).all() and dist.min() > .0001
            test[mode] = 1-dist.min()
            assert abs(test[mode] - stored[context][mode]['max_cosine']) < 1e-10
        result[context] = dict(comparisons_each=dist.size, maximum_cosine=test)
    return result


if __name__ == '__main__':
    output = {'started_UTC': now(), 'command':'python scripts/finish_checks.py',
              'fingerprint':'SHA-256 on common unnormalized uint16 expression vectors'}
    meta, pairs, ix, sources = extract_train()
    a_set = set(read(sp / 'test.json')['replogle.k562'])
    prints, ids = set(), set()
    for tag, panel in [('essential','A'), ('gwps','C')]:
        summary, prints, ids, names, genes, change = raw_data(tag, sources, meta, a_set, ids, prints)
        output[panel] = dict(raw=summary, recovered=verify_panel(panel,meta,pairs,ix,sources,names,genes,change))
        print(panel, output[panel]['recovered'], flush=True)
    output['aggregate_overlap'] = overlap(meta, pairs)
    output['finished_UTC'] = now()
    save(ev / 'finish_checks.json', output)
    print(output['finished_UTC'])
