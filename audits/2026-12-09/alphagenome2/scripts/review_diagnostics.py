"""Finish-review sensitivities and overlap counts; all primary decision rules remain frozen."""

import json
import numpy as np
import pandas as pd
from scipy.stats import t
from common import E, R, dump


def disjoint_check(genes, pairs, shared):
    from expression import rank_unit
    from common import CACHE, get

    model = pd.read_pickle(get("scores_rna.pkl"))
    refs = (
        pd.read_csv(get("reference_conditions.tsv"), sep="\t")
        .condition.str.split("_")
        .str[-1]
        .tolist()
    )
    estimates = []
    for panel, fold in [("A", 3), ("B", 4)]:
        full = genes[genes.panel == panel].reset_index(drop=True)
        g = full[~full.block.isin(shared)]
        pred = model[f"r{fold}"]["ref-FOLD_1"]["lp"][g.cache_row].T
        if panel == "A":
            obs = model["r3"]["ref-FOLD_1"]["lt"][g.cache_row].T
            labels = np.asarray(refs)
            donors = np.repeat("pooled", len(refs))
        else:
            b = np.load(CACHE / "b_measures.npz")
            assert list(b["gene"]) == list(full.gene_id)
            obs = b["count"][:, g.index]
            labels, donors = b["target"], b["donor"]
        p = pairs[pairs.panel == panel]
        counts = p.pivot(index="target", columns="source_index", values="band")
        target = list(counts.index)

        def delta(c, take):
            means = np.stack([c[take & (labels == ct)].mean(axis=0) for ct in target])
            return float(
                np.mean(
                    [
                        y[x == 0].mean() - y[x == 3].mean()
                        for x, y in zip(counts.to_numpy(), means)
                    ]
                )
            )

        def cor(ix):
            return rank_unit(obs[:, ix]) @ rank_unit(pred[:, ix]).T

        use = np.ones(len(labels), bool)
        complete = cor(np.ones(len(g), bool))
        estimate = delta(complete, use)
        by_block = np.array(
            [delta(cor(g.block.values != k), use) for k in g.block.unique()]
        )
        variance = (len(by_block) - 1) * np.var(by_block)
        df = len(by_block) - 1
        if panel == "B":
            by_donor = np.array(
                [delta(complete, donors != k) for k in np.unique(donors)]
            )
            variance += (len(by_donor) - 1) * np.var(by_donor)
            df = min(df, len(by_donor) - 1)
        hw = t.ppf(0.975, df) * np.sqrt(variance)
        estimates.append(
            dict(
                panel=panel,
                genes=len(g),
                blocks=g.block.nunique(),
                estimate=estimate,
                lower=float(estimate - hw),
                upper=float(estimate + hw),
            )
        )
    return estimates


def main():
    p = pd.read_csv(E / "expression_gene_panel.tsv.gz", sep="\t").query("eligible")
    pairs = pd.read_csv(E / "expression_pairs.tsv", sep="\t").query("eligible")
    a, b = [p[p.panel == s] for s in "AB"]
    nearest = []
    for x in b.itertuples():
        other = a[a.chrom == x.chrom]
        if len(other):
            nearest.append(
                max(
                    0, int(np.min(np.maximum(other.start - x.end, x.start - other.end)))
                )
            )
    report = {
        "shared_gene_ids": len(set(a.gene_id) & set(b.gene_id)),
        "shared_5Mb_bins": len(set(a.block) & set(b.block)),
        "shared_chromosomes": len(set(a.chrom) & set(b.chrom)),
        "minimum_cross_panel_gene_body_gap_bp_on_shared_chromosomes": min(nearest),
        "shared_reference_conditions": len(
            set(pairs[pairs.panel == "A"].source)
            & set(pairs[pairs.panel == "B"].source)
        ),
        "shared_target_cell_ontology_ids": len(
            set(pairs[pairs.panel == "A"].target)
            & set(pairs[pairs.panel == "B"].target)
        ),
        "diagnostic": "Post-primary overlap audit, chromosome-level intervals and a sensitivity that removes every shared 5-Mb bin from both panels. The original decision uses the frozen, full eligible panels.",
    }
    rows = []
    for s in "AB":
        j = json.loads((R / f"expression_{s}.json").read_text())
        qq = pairs[pairs.panel == s]
        d = pd.read_csv(R / f"expression_{s}_deletions.tsv", sep="\t")
        vals = d[d.unit == "chromosome"].contrast
        v = (len(vals) - 1) * np.var(vals, ddof=0)
        df = len(vals) - 1
        if s == "B":
            dn = d[d.unit == "donor"].contrast
            v += (len(dn) - 1) * np.var(dn, ddof=0)
            df = min(df, len(dn) - 1)
        h = t.ppf(0.975, df) * np.sqrt(v)
        rows.append(
            dict(
                panel=s,
                integer_distance_levels=qq.distance.nunique(),
                min_distance=int(qq.distance.min()),
                max_distance=int(qq.distance.max()),
                chromosomes=len(vals),
                contrast=j["contrast"],
                coarse_lower=j["contrast"] - h,
                coarse_upper=j["contrast"] + h,
                df=df,
                reference_ties=len(qq) - qq.distance.nunique(),
            )
        )
    report["panels"] = rows
    report["strictly_disjoint_5Mb_sensitivity"] = disjoint_check(
        p, pairs, set(a.block) & set(b.block)
    )
    dump(E / "review_diagnostics.json", report)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
