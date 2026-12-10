"""Evaluate frozen reference-cell distances with paired block and donor uncertainty."""

from datetime import datetime, timezone
import argparse
import json
import numpy as np
import pandas as pd
from scipy import stats
from common import CACHE, E, S, R, get, dump, sha


def rank_unit(matrix):
    r = stats.rankdata(matrix, axis=1).astype(float)
    r -= r.mean(axis=1, keepdims=True)
    norms = np.linalg.norm(r, axis=1, keepdims=True)
    if np.any(norms == 0):
        raise ValueError("Nonidentifiable rank correlation")
    return r / norms


def estimate(panel):
    gate = json.loads((E / "split_audit.json").read_text())
    if not gate["panels"][panel]["passed"]:
        raise RuntimeError("Panel gate failed")
    if panel == "B":
        release = json.loads((S / "replication_release.json").read_text())
        assert (
            release["A_supported"]
            and release["design"] == sha(S / "design.md")
            and release["gene_panel"] == sha(E / "expression_gene_panel.tsv.gz")
            and release["pairs"] == sha(E / "expression_pairs.tsv")
        )
    gene = pd.read_csv(E / "expression_gene_panel.tsv.gz", sep="\t")
    gene = gene[(gene.panel == panel) & gene.eligible].copy()
    pair = pd.read_csv(E / "expression_pairs.tsv", sep="\t")
    pair = pair[(pair.panel == panel) & pair.eligible].copy()
    refs = (
        pd.read_csv(get("reference_conditions.tsv"), sep="\t")
        .condition.str.split("_")
        .str[-1]
        .tolist()
    )
    release = pd.read_pickle(get("scores_rna.pkl"))["r3" if panel == "A" else "r4"][
        "ref-FOLD_1"
    ]
    idx = gene.cache_row.to_numpy()
    pred = release["lp"][idx].T.copy()
    targets = sorted(pair.target.unique())
    if panel == "A":
        obs = release["lt"][idx].T[[refs.index(t) for t in targets]]
        label = np.array(targets)
        donor = np.repeat("pooled", len(label))
    else:
        data = np.load(CACHE / "b_measures.npz")
        assert list(data["gene"]) == list(gene.gene_id)
        obs = data["count"]
        donor = data["donor"]
        label = data["target"]
        assert set(label) == set(targets) and len(donor) == len(obs)
    dd = (
        pair.pivot(index="target", columns="source_index", values="distance")
        .loc[targets]
        .to_numpy()
    )
    bands = np.digitize(dd, [2, 4, 6], right=True)
    baseline = gene.gtex_blood_tpm.to_numpy()[None, :]
    src = np.vstack([pred, baseline])

    def correlate(keep):
        return rank_unit(obs[:, keep]) @ rank_unit(src[:, keep]).T

    def average_targets(c, cells):
        return np.stack([c[cells & (label == t)].mean(axis=0) for t in targets])

    def statistic(m):
        points = [
            np.mean([np.mean(row[b == k]) for row, b in zip(m[:, :-1], bands)])
            for k in range(4)
        ]
        return np.array([*points, points[0] - points[3], m[:, -1].mean()])

    allgenes = np.ones(len(gene), bool)
    allcells = np.ones(len(label), bool)
    mat = correlate(allgenes)
    mean = average_targets(mat, allcells)
    theta = statistic(mean)
    rows = []
    for j, (d, t) in enumerate(zip(donor, label)):
        k = targets.index(t)
        for s, source in enumerate(refs):
            rows.append(
                [
                    panel,
                    d,
                    t,
                    "UBERON:0002371_" + source,
                    int(dd[k, s]),
                    int(bands[k, s]),
                    len(gene),
                    mat[j, s],
                    mat[j, -1],
                ]
            )
    pd.DataFrame(
        rows,
        columns=[
            "panel",
            "donor",
            "target",
            "source",
            "distance",
            "band",
            "genes",
            "spearman",
            "baseline",
        ],
    ).to_csv(
        R / f"expression_{panel}_pair_scores.tsv.gz",
        sep="\t",
        index=False,
        compression={"method": "gzip", "mtime": 0},
    )
    variants = {}
    for cluster, key in [
        ("block", gene.block.to_numpy()),
        ("chromosome", gene.chrom.to_numpy()),
    ]:
        variants[cluster] = {
            v: statistic(average_targets(correlate(key != v), allcells))
            for v in np.unique(key)
        }
    if panel == "B":
        variants["donor"] = {
            v: statistic(average_targets(mat, donor != v)) for v in np.unique(donor)
        }
    jk = []
    for kind, runs in variants.items():
        for name, v in runs.items():
            jk.append([panel, kind, name, *v])
    pd.DataFrame(
        jk,
        columns=[
            "panel",
            "unit",
            "omitted",
            "band0",
            "band1",
            "band2",
            "band3",
            "contrast",
            "baseline",
        ],
    ).to_csv(R / f"expression_{panel}_deletions.tsv", sep="\t", index=False)

    def var(k):
        a = np.stack(list(variants[k].values()))
        return ((a - a.mean(axis=0)) ** 2).sum(axis=0) * (len(a) - 1) / len(a)

    variance = var("block")
    df = len(variants["block"]) - 1
    if panel == "B":
        variance += var("donor")
        df = min(df, len(variants["donor"]) - 1)
    half = stats.t.ppf(0.975, df) * np.sqrt(variance)
    curve = []
    for b in range(4):
        cells = pair[pair.band == b]
        curve.append(
            [
                panel,
                b,
                cells.distance.min(),
                cells.distance.max(),
                sum(np.mean(dd[i][bands[i] == b]) for i in range(len(targets)))
                / len(targets),
                len(cells),
                len(targets),
                len(gene),
                len(variants["block"]),
                theta[b],
                theta[b] - half[b],
                theta[b] + half[b],
                theta[-1],
                theta[-1] - half[-1],
                theta[-1] + half[-1],
            ]
        )
    pd.DataFrame(
        curve,
        columns=[
            "panel",
            "band",
            "min_edges",
            "max_edges",
            "mean_edges",
            "pairs",
            "targets",
            "genes",
            "blocks",
            "spearman",
            "lo",
            "hi",
            "baseline",
            "baseline_lo",
            "baseline_hi",
        ],
    ).to_csv(R / f"expression_{panel}_curve.tsv", sep="\t", index=False)
    fine = []
    for dist in sorted(np.unique(dd)):
        v = [
            np.mean(row[:-1][x == dist])
            for row, x in zip(mean, dd)
            if np.any(x == dist)
        ]
        fine.append([panel, dist, int((dd == dist).sum()), len(v), np.mean(v)])
    pd.DataFrame(
        fine, columns=["panel", "distance", "pairs", "represented_targets", "spearman"]
    ).to_csv(R / f"expression_{panel}_integer_distances.tsv", sep="\t", index=False)
    rng = np.random.default_rng(4917)
    null = []
    for _ in range(1999):
        perm = rng.permutation(len(refs))
        null.append(statistic(np.column_stack([mean[:, perm], mean[:, -1]]))[4])
    perm_p = float((1 + np.sum(np.array(null) >= theta[4])) / 2000)
    pd.DataFrame({"null_contrast": null}).to_csv(
        R / f"expression_{panel}_permutation.tsv.gz",
        sep="\t",
        index=False,
        compression={"method": "gzip", "mtime": 0},
    )
    keep = np.array([np.any((x > 0) & (x <= 2)) for x in dd])
    noexact = float(
        np.mean(
            [
                row[:-1][(x > 0) & (x <= 2)].mean() - row[:-1][x >= 7].mean()
                for row, x in zip(mean[keep], dd[keep])
            ]
        )
    )
    # This diagnostic removes common between-gene expression. Cross-target centering
    # uses measured profiles only inside the outcome metric, never for any prediction.
    olog = (
        obs.astype(float)
        if panel == "A"
        else np.log2(1 + obs / obs.sum(axis=1, keepdims=True) * 1e6)
    )
    om = average_targets(olog, allcells).mean(axis=0)
    pres = pred - pred.mean(axis=0)
    cm = rank_unit(olog - om) @ rank_unit(pres).T
    resid = statistic(
        np.column_stack([average_targets(cm, allcells), np.zeros(len(targets))])
    )
    trend = float(stats.spearmanr(np.arange(4), theta[:4]).statistic)
    minchrom = float(min(v[4] for v in variants["chromosome"].values()))
    checks = {
        "meaningful_lower_bound": bool(theta[4] - half[4] > 0.03),
        "point_at_least_003": bool(theta[4] >= 0.03),
        "halfwidth_at_most_004": bool(half[4] <= 0.04),
        "four_band_trend": trend <= -0.8,
        "max_adjacent_increase": bool(max(np.diff(theta[:4])) <= 0.015),
        "label_permutation": perm_p <= 0.025,
        "all_chromosome_deletions_positive": minchrom > 0,
    }
    result = dict(
        panel=panel,
        genes=len(gene),
        blocks=len(variants["block"]),
        chromosomes=len(variants["chromosome"]),
        donors=len(variants.get("donor", {})) or None,
        targets=len(targets),
        pairs=len(pair),
        donor_target_profiles=len(obs),
        contrast=float(theta[4]),
        lower=float(theta[4] - half[4]),
        upper=float(theta[4] + half[4]),
        halfwidth=float(half[4]),
        df=df,
        trend=trend,
        min_chromosome_delete=minchrom,
        permutation_p=perm_p,
        no_exact_contrast=noexact,
        no_exact_targets=int(sum(keep)),
        centered_rank_curve=resid[:4].tolist(),
        criteria=checks,
        supported=all(checks.values()),
        source="verified publicly archived AG2 reference FOLD_1 outputs, no fresh inference",
    )
    dump(R / f"expression_{panel}.json", result)
    print(json.dumps(result, indent=2))


def release():
    a = json.loads((R / "expression_A.json").read_text())
    gate = json.loads((E / "split_audit.json").read_text())
    if not a["supported"] or not gate["panels"]["B"]["passed"]:
        raise RuntimeError("B stays reserved")
    p = S / "replication_release.json"
    if p.exists():
        return
    dump(
        p,
        dict(
            utc=datetime.now(timezone.utc).isoformat(),
            A_supported=True,
            design=sha(S / "design.md"),
            reservation=sha(S / "reservation.json"),
            A_result=sha(R / "expression_A.json"),
            gene_panel=sha(E / "expression_gene_panel.tsv.gz"),
            pairs=sha(E / "expression_pairs.tsv"),
            source_gate=sha(E / "split_audit.json"),
            lineage="GSE194122 multi-site assay of 12 healthy marrow donors vs GSE308956 primary arthroplasty collection. Independent procurement and study accessions. B contains only non-CHIP normal cells. Fold4 genes are distinct from and more than 1 Mb from A. Same cached reference model run, distinct input genes. No reserved observations accessed.",
            remaining_unknown="Cross-study personal identities unavailable for deidentified cohorts. Independent recruitment and geographically and temporally distinct sample protocols support study independence. The model used GSE194122 on training regions. No claim of unseen cell types.",
        ),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("action", choices=["A", "B", "release"])
    a = ap.parse_args()
    if a.action == "release":
        release()
    else:
        estimate(a.action)
