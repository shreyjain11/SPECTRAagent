"""Locked reference-transfer analysis. No API calls."""

import numpy as np, pandas as pd, scipy.sparse as sp, h5py, sys
from scipy.stats import rankdata, t
from sources import dump, D, P
from linkage import load, contexts
from panel import evidence, manifest, R


def logcpm(x):
    assert np.isfinite(x).all() and (x >= 0).all() and (x.sum(axis=1) > 0).all()
    return np.log2(1 + x * 1e6 / x.sum(axis=1, keepdims=True))


def unit(x):
    z = x - x.mean(axis=-1, keepdims=True)
    norm = np.linalg.norm(z, axis=-1, keepdims=True)
    return z / np.where(norm > 0, norm, 1.0)


def deviations(x, d=None):
    if d is None:
        return x - x.mean(axis=0)
    z = x.copy()
    for k in np.unique(d):
        z[d == k] -= x[d == k].mean(axis=0)
    return z


def aggregate(p, c):
    """Sum by donor and target. Raw, normal measurements only enter the estimator."""
    f = pd.read_csv(D / (p + "_eligible.csv"))
    mat = pd.read_csv(P / (p + "_genes.csv"))
    f["ti"] = f.target.map(c.celltype.tolist().index)
    levels = f.groupby(["d", "study", "target", "ti"]).size().reset_index(name="cells")
    levels["k"] = levels.index
    f = f.merge(levels, how="left", validate="m:1").sort_values("i")
    np.random.default_rng(617)
    subset = f.groupby("k").sample(n=min(20, int(f.cells.min())), random_state=617)
    assert not f.i.duplicated().any()
    with h5py.File(D / (p + ".h5ad")) as h:
        root = h["raw/X"]
        n, m = root.attrs["shape"]
        ix = np.r_[f.k, subset.k + len(levels)]
        A = sp.csr_matrix(
            (np.ones(len(ix)), (ix, np.r_[f.i, subset.i])), shape=(len(levels) * 2, n)
        )
        ptr = root["indptr"][:]
        vals = np.zeros((len(levels) * 2, len(mat)))
        for j in range(0, n, 4096):
            j2 = min(j + 4096, n)
            W = A[:, j:j2]
            if not W.nnz:
                continue
            sl = slice(ptr[j], ptr[j2])
            X = sp.csr_matrix(
                (root["data"][sl], root["indices"][sl], ptr[j : j2 + 1] - ptr[j]),
                shape=(j2 - j, m),
            )
            selected = X[:, mat.feature.to_numpy()]
            counted = selected[np.unique(W.indices)]
            assert (counted.data >= 0).all() and np.allclose(
                counted.data, np.rint(counted.data)
            )
            vals += (W @ selected).toarray()
    Y, Y20 = np.split(vals, 2)
    # Cell metadata and raw outcomes stay local. Separate public rows hold correlations.
    np.savez_compressed(
        D / (p + "_aggregate.npz"), Y=Y, Y20=Y20, genes=mat.gene.to_numpy(dtype="U")
    )
    return levels, mat, Y, Y20


def ci(x):
    x = np.asarray(x, dtype=float)
    mean = x.mean()
    half = t.ppf(0.975, len(x) - 1) * x.std(ddof=1) / np.sqrt(len(x))
    return dict(mean=mean, lo=mean - half, hi=mean + half, half=half)


def getweight(rows, level="level", how="both"):
    # Each donor contributes equally, then target, then candidate condition.
    z = rows.copy()
    s = z[level]
    if how == "both":
        z["sign"] = (s == 1).astype(int) - (s == 5).astype(int)
    else:
        z["sign"] = s.eq(how).astype(int)
    z["within"] = z.sign / z.groupby(["d", "k", level]).k.transform("size")
    return (z.within / z.groupby("d").k.transform("nunique") / z.d.nunique()).values


def donor_table(rows, value="r", level="level"):
    a = (
        rows.groupby(["d", "k", level])[value]
        .mean()
        .groupby(["d", level])
        .mean()
        .unstack()
    )
    return a


def contrast(rows, value="r", level="level"):
    a = donor_table(rows, value, level)
    return a[1] - a[5]


def curves(rows):
    full = []
    for l in ["level", "fine", "rank"]:
        for v in [
            "sim",
            "r",
            "zero",
            "length",
            "raw",
            "agnostic",
            "ranks",
            "expanded",
            "thin",
        ]:
            T = donor_table(rows, v, l)
            for k in T:
                r = rows[rows[l] == k]
                full.append(
                    dict(
                        grouping=l,
                        metric=v,
                        level=k,
                        **ci(T[k].dropna()),
                        donors=T[k].count(),
                        n=len(r),
                        targets=r.ti.nunique(),
                        sources=r.si.nunique(),
                        pairs=len(r[["ti", "si"]].drop_duplicates()),
                    )
                )
    return pd.DataFrame(full)


def blocks(Y, F, block, pairs, w, ns, seed=865):
    """Exact correlations with multinomial weights on fixed genomic blocks."""
    rng = np.random.default_rng(seed)
    ids, group = np.unique(block, return_inverse=True)
    Z = sp.csr_matrix(
        (np.ones(len(group)), (np.arange(len(group)), group)),
        shape=(len(group), len(ids)),
    )
    X = Y[pairs.k.values]
    V = F[pairs.si.values]
    prod = (X * V) @ Z
    sums = [a @ Z for a in (Y, F, Y**2, F**2)]
    count = Z.sum(axis=0).A1
    ix, iy = pairs.k.values, pairs.si.values
    res = []
    for a in range(0, ns, 40):
        b = rng.multinomial(
            len(ids), np.ones(len(ids)) / len(ids), size=min(40, ns - a)
        ).T
        n = count @ b
        x, y, x2, y2 = [s @ b for s in sums]
        vx = x2 - x * x / n
        vy = y2 - y * y / n
        r = (prod @ b - x[ix] * y[iy] / n) / np.sqrt(np.maximum(1e-24, vx[ix] * vy[iy]))
        res.append(w @ r)
    b = np.concatenate(res)
    return dict(
        lo=np.quantile(b, 0.025),
        hi=np.quantile(b, 0.975),
        draws=len(b),
        blocks=len(ids),
    )


def run(p):
    gate, files = manifest(p)
    assert gate["gate"]
    evidence("before_" + p, files)
    c = contexts()
    groups, mat, V, T = aggregate(p, c)
    d = groups.d.to_numpy()
    groups.ti.to_numpy()
    pairs = pd.read_csv(P / (p + "_pairs.csv"))
    rows = groups.merge(pairs, on=["target", "ti"], validate="m:m")
    assert len(rows) == len(groups) * 20 and rows.si.ne(rows.ti).all()
    main = mat.main.to_numpy()
    link = pd.read_csv(P / "cache_map.csv.gz").set_index("gene").loc[mat.gene]
    assert np.array_equal(link.row, mat.row) and link.strict.all()
    length = np.log1p((link.end - link.start).to_numpy()[main])
    # Prespecified fixed sequence-only baselines scored first.
    O = logcpm(V[:, main])
    Y = deviations(O, d)
    rows["length"] = (unit(Y) @ unit(length))[rows.k]
    rows["zero"] = 0.0
    print(p, "fixed control", rows.length.mean(), flush=True)
    z = load("s2f/fold4/cache/scores_rna.pkl")
    LP = z["r4"]["ref-FOLD_1"]["lp"]
    assert LP.shape == (2712, 21) and np.isfinite(LP).all()
    F = np.exp2(LP[mat.row].T.astype(float)) - 1
    L = logcpm(F[:, main])
    X = deviations(L)
    oracle = unit(Y) @ unit(X).T
    acc = unit(O) @ unit(L).T
    ctrls = {
        "r": oracle,
        "raw": acc,
        "ranks": unit(rankdata(Y, axis=1)) @ unit(rankdata(X, axis=1)).T,
        "expanded": unit(deviations(logcpm(V), d)) @ unit(deviations(logcpm(F))).T,
        "thin": unit(deviations(logcpm(T[:, main]), d)) @ unit(X).T,
    }
    for k, v in ctrls.items():
        rows[k] = v[rows.k, rows.si]
    agn = unit((L.sum(axis=0) - L) / 20.0)
    rows["agnostic"] = (unit(O) @ agn.T)[rows.k, rows.ti]
    groups["r"] = oracle[groups.k, groups.ti]
    groups["raw"] = acc[groups.k, groups.ti]
    groups["flat"] = 0.0
    groups["agnostic"] = (unit(O) @ agn.T)[groups.k, groups.ti]
    groups.to_csv(R / (p + "_matched.csv"), index=False)
    # Group and reference indexes only. No gene scores or action rankings.
    rows.to_csv(
        R / (p + "_scores.csv.gz"),
        index=False,
        float_format="%.12g",
        compression={"method": "gzip", "mtime": 0},
    )
    curve = curves(rows)
    curve.to_csv(R / (p + "_curve.csv"), index=False)
    base = donor_table(rows)
    diff = contrast(rows)
    test = ci(diff)
    sec = {
        k: ci(contrast(rows, k))
        for k in ["raw", "length", "agnostic", "ranks", "expanded", "thin"]
    }
    for part in ["left", "right"]:
        sec[part] = ci(contrast(rows, level="level_" + part))
    # Regress r on measured similarity with source and donor-by-target intercepts.
    A = pd.get_dummies(rows[["si", "k"]].astype(str), dtype=float).to_numpy()
    slope = np.linalg.lstsq(np.c_[rows.sim, A], rows.r, rcond=None)[0][0]
    c1 = np.polyfit(np.arange(1, 6), base.mean(axis=0), 1)[0]
    loo = []
    for term in ("si", "ti", "d"):
        for val in sorted(rows[term].unique()):
            sub = rows[rows[term] != val]
            loo.append(dict(term=term, omitted=val, delta=contrast(sub).mean()))
    out = pd.DataFrame(loo)
    out.to_csv(R / (p + "_deletions.csv"), index=False)
    assert np.isfinite(out.delta).all()
    w = getweight(rows)
    assert np.isclose(w @ rows.r, diff.mean())
    nperm = 1999
    rng = np.random.default_rng(920)
    weights = sp.csr_matrix((w, (rows.k, rows.si)), shape=oracle.shape).toarray()
    perm = np.array(
        [(weights * oracle[:, rng.permutation(21)]).sum() for _ in range(nperm)]
    )
    pval = (1 + (perm >= test["mean"]).sum()) / (1 + nperm)
    gboot = blocks(Y, X, link.block.to_numpy()[main], rows, w, 999)
    studies = groups[["d", "study"]].drop_duplicates().set_index("d").study
    subset = diff.groupby(studies).agg(["mean", "size"]).to_dict("index")
    stats = dict(
        primary=test,
        paired_sd=diff.std(ddof=1),
        donors=len(diff),
        positive=int((diff > 0).sum()),
        halves=[diff.iloc[i::2].mean() for i in (0, 1)],
        strata=subset,
        decline_per_level=-c1,
        partial_slope_per_01=slope * 0.1,
        permutation_p=pval,
        permutation_draws=nperm,
        deletion_min=out.groupby("term").delta.min().to_dict(),
        genomic=gboot,
        sensitivity=sec,
        matched={
            k: ci(groups.groupby("d")[k].mean()) for k in ["r", "raw", "agnostic"]
        },
    )
    tar = rows.groupby(["target", "level"]).r.mean().unstack()
    stats["targets_positive"] = int((tar[1] > tar[5]).sum())
    criteria = dict(
        meaningful=test["lo"] > 0.05,
        precision=test["half"] <= 0.08,
        decline=c1 < 0,
        donors=float((diff > 0).mean()) >= 0.7,
        halves=min(stats["halves"]) > 0,
        blocks=gboot["lo"] > 0,
        partial=slope > 0,
        deletion=out.delta.min() > 0,
        permutation=pval <= 0.025,
        **{
            k: sec[k]["mean"] > 0
            for k in ["raw", "ranks", "expanded", "thin", "left", "right"]
        },
    )
    stats["criteria"] = {k: bool(v) for k, v in criteria.items()}
    stats["decision"] = (
        "supported"
        if all(criteria.values())
        else "below_margin"
        if test["hi"] < 0.05 and criteria["precision"]
        else "inconclusive"
    )
    dist = []
    matched = groups.copy()
    matched["si"] = matched.ti
    mw = (1 / matched.groupby("d").k.transform("size") / matched.d.nunique()).to_numpy()
    for i in range(1, 5):
        q = (mat.gap_level == i).to_numpy()[main]
        result = (unit(Y[:, q]) @ unit(X[:, q]).T)[matched.k, matched.ti]
        dist.append(
            dict(
                level=i,
                n=int(q.sum()),
                similarity=mat.loc[mat.gap_level == i, "proximity"].mean(),
                r=mw @ result,
                **blocks(
                    Y[:, q],
                    X[:, q],
                    link.block.to_numpy()[main][q],
                    matched,
                    mw,
                    999,
                    100 + i,
                ),
                length_control=mw @ (unit(Y[:, q]) @ unit(length[q])),
                zero=0.0,
            )
        )
    pd.DataFrame(dist).to_csv(R / (p + "_distance.csv"), index=False)
    if p == "B":
        a = np.load(D / "A_aggregate.npz")
        _, ia, ib = np.intersect1d(
            pd.read_csv(P / "A_genes.csv").gene, mat.gene, return_indices=True
        )
        left = a["Y"][:, ia]
        right = V[:, ib]
        cs = unit(logcpm(left)) @ unit(logcpm(right)).T
        stats["overlap_counts"] = dict(
            shared=len(ia),
            identical_raw=len(
                {ident_bytes(x) for x in left} & {ident_bytes(x) for x in right}
            ),
            near_duplicate_log_r_0999=int((cs > 0.999).sum()),
            max_log_r=cs.max(),
        )
        assert cs.max() < 0.999
    dump(R / (p + "_metrics.json"), stats)
    evidence(
        "after_" + p,
        [
            R / (p + "_" + x)
            for x in [
                "scores.csv.gz",
                "matched.csv",
                "curve.csv",
                "deletions.csv",
                "distance.csv",
                "metrics.json",
            ]
        ],
    )
    print(curve.query("grouping=='level' and metric=='r'")[["mean", "lo", "hi"]])
    print(stats)


def ident_bytes(x):
    import hashlib

    return hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()


if __name__ == "__main__":
    run(sys.argv[1])
