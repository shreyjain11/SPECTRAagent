"""Post-hoc sensitivity to panel support and genomic resampling. No changes to original decisions."""

import numpy as np, pandas as pd
from scipy.stats import binomtest
from sources import D, P, dump
from score import R, logcpm, unit, deviations, ci, contrast
from linkage import load


def audit(p):
    rows = pd.read_csv(R / (p + "_scores.csv.gz"))
    matched = pd.read_csv(R / (p + "_matched.csv"))
    meta = pd.read_csv(P / (p + "_genes.csv"))
    g = meta.loc[meta.main]
    V = np.load(D / (p + "_aggregate.npz"))["Y"][:, meta.main.to_numpy()]
    F = (
        np.exp2(
            load("s2f/fold4/cache/scores_rna.pkl")["r4"]["ref-FOLD_1"]["lp"][
                g.row
            ].T.astype(float)
        )
        - 1
    )
    Y = deviations(logcpm(V), matched.d.to_numpy())
    X = deviations(logcpm(F))
    frames = []
    for level in [1, 2, 3, 4]:
        mask = g.gap_level.eq(level).to_numpy()
        r = (unit(Y[:, mask]) @ unit(X[:, mask]).T)[matched.k, matched.ti]
        out = matched[["d", "k"]].copy()
        out["level"] = level
        out["r"] = r
        frames.append(out)
    dist = pd.concat(frames)
    est = dist.groupby(["d", "level"]).r.mean().groupby("level").mean()
    assert np.allclose(est, pd.read_csv(R / (p + "_distance.csv")).r)
    dist.to_csv(R / (p + "_distance_rows.csv"), index=False)
    # Retain comparable classes with >= half of the donors in both cohorts.
    supported = []
    for q in "AB":
        a = pd.read_csv(P / (q + "_groups.csv"))
        n = a.groupby("target").size()
        supported.append(set(n.index[n >= a.d.nunique() / 2]))
    sub = rows[rows.target.isin(supported[0] & supported[1])]
    delta = contrast(rows)
    controls = {
        "at_least_half": dict(
            classes=len(supported[0] & supported[1]), **ci(contrast(sub))
        ),
        "sign_test": float(
            binomtest(
                int((delta > 0).sum()), len(delta), p=0.5, alternative="greater"
            ).pvalue
        ),
    }
    # Recenter on donors' matched categories and compare the same observed-source pairs.
    full = []
    for idx, df in matched.groupby("d"):
        menu = set(df.ti)
        pairs = rows[(rows.d == idx) & rows.si.isin(menu)].copy()
        centered = logcpm(F) - logcpm(F)[list(menu)].mean(axis=0)
        pairs["temp"] = (unit(Y) @ unit(centered).T)[pairs.k, pairs.si]
        pct = pairs.groupby("ti").sim.rank(ascending=False, method="average", pct=True)
        full.append(
            pairs[pct <= 0.25].groupby("ti").temp.mean().mean()
            - pairs[pct > 0.75].groupby("ti").temp.mean().mean()
        )
    controls["own_menu_recenter"] = ci(full)
    # Joint perturbation of donors and chromosomes, with replacement, weights shared across targets.
    chrom = pd.read_csv(P / "cache_map.csv.gz").set_index("gene").loc[g.gene].chrom
    wt = rows[rows.level.isin([1, 5])].copy()
    wt["w"] = (
        np.where(wt.level == 1, 1.0, -1.0)
        / wt.groupby(["k", "level"]).si.transform("size")
        / wt.groupby("d").k.transform("nunique")
    )
    ids, group = np.unique(chrom, return_inverse=True)
    Z = np.eye(len(ids))[group]
    cross = (Y[wt.k] * X[wt.si]) @ Z
    sums = [s @ Z for s in (Y, X, Y**2, X**2)]
    rng = np.random.default_rng(1626)
    nD = matched.d.nunique()
    A = np.eye(nD)[wt.d] * wt.w.to_numpy()[:, None]
    delta = []
    for j in range(20):
        b = rng.multinomial(len(ids), np.ones(len(ids)) / len(ids), size=50).T
        donors = rng.multinomial(nD, np.ones(nD) / nD, size=50).T / nD
        n = Z.sum(axis=0) @ b
        x, y, x2, y2 = [s @ b for s in sums]
        ux = x2 - x * x / n
        vy = y2 - y * y / n
        r = (cross @ b - x[wt.k] * y[wt.si] / n) / np.sqrt(
            np.maximum(1e-24, ux[wt.k] * vy[wt.si])
        )
        delta.extend(((A.T @ r) * donors).sum(axis=0))
    controls["joint_chromosome_donor"] = dict(
        lo=np.percentile(delta, 2.5),
        hi=np.percentile(delta, 97.5),
        reps=len(delta),
        chromosomes=len(ids),
    )
    dump(R / (p + "_robustness.json"), controls)
    print(p, controls)


if __name__ == "__main__":
    for p in "AB":
        audit(p)
