"""Retrospective sign audit of an ascertained prediction archive. No variant scoring or designs."""

import sys, zipfile, hashlib
from pathlib import Path
import numpy as np, pandas as pd
from sources import D, P, verify, dump
from remote_qtl import U, archive, blocks, rows, TEST, FILES
from linkage import parse
from panel import evidence, R


def qualified(i):
    verify(
        [
            "v1.1.zip",
            "qtl.tsv",
            "columns.md",
            "client.py",
            "vs.py",
            i + ".tbi",
            "46.gtf.gz",
        ]
    )
    f = pd.read_csv(D / "qtl.tsv", sep="\t").query("dataset_id=='QTD000" + i + "'")
    assert (
        len(f) == 1
        and f.condition_label.iloc[0] == "naive"
        and f.quant_method.iloc[0] == "ge"
    )
    assert (
        "alternative allele (also the effect allele)" in (D / "columns.md").read_text()
    )
    z = zipfile.ZipFile(D / "v1.1.zip")
    trace = []
    for path, fn in zip(FILES, ["code/25_fairfax_v2.py", "code/30_fairfax_gapfill.py"]):
        s = z.read(fn).decode()
        for token in [
            "alphagenome.models.v2",
            "c2.create(",
            '"ctrl": ctrl',
            "mono_ctrl_",
            "SC_GENE_EXPRESSION_DENOISED",
            "d.gene_id == r.gene",
            "cell_conditioning=conds[role]",
            '"dn_lfc"',
            "SEQUENCE_LENGTH_1MB",
            "d.variant_scorer.map(tag_of)",
        ]:
            assert token in s, token
        assert "model_version" not in s
        trace.append(
            dict(
                file=path,
                generator=fn,
                script_sha256=hashlib.sha256(z.read(fn)).hexdigest(),
                table_sha256=hashlib.sha256(z.read(path)).hexdigest(),
            )
        )
    s = z.read("code/17_build_B.py").decode()
    assert (
        '("ctrl", "2.1"' in s
        and "GSM2560248" in s
        and "CD14+ Monocytes" in s
        and "singlet" in s
    )
    assert (
        "ALL_FOLDS: Model trained on all folds (default)"
        in (D / "client.py").read_text()
    )
    s = (D / "vs.py").read_text()
    assert (
        "'SC_GENE_EXPRESSION_DENOISED': GeneMaskLFCScorer" in s
        and "between ALT and REF" in s
    )
    src = archive()
    v = src.loc[src.eligible].copy()
    ref = parse(46)
    # Match using gene, chromosome and strand-aware v46 TSS coordinate only.
    v = v.merge(
        ref[["gene", "chrom", "strand", "start", "end"]].rename(columns={"chrom": "c"}),
        on=["gene", "c"],
        how="left",
        validate="m:1",
    )
    assert len(v) == src.eligible.sum() and not v.start.isna().any()
    v["distance"] = np.abs(
        v.pos - np.where(v.strand == "+", v.start + 1, v.end)
    ).astype(int)
    v["band"] = np.digitize(v.distance, [10000, 50000, 200000]) + 1
    v["binary"] = 1 + v.distance.ge(50000).astype(int)
    v["sim"] = 1 / (1 + v.distance / 1e4)
    # Merge even across arbitrary 2 Mb boundaries for shared genes or sites.
    lab = pd.factorize(v.c + "_" + ((v.pos - 1) // 2000000).astype(str))[0]
    for k in ["gene", "variant"]:
        for a in v.groupby(k).indices.values():
            lab[np.isin(lab, lab[a])] = lab[a].min()
    v["cluster"] = pd.factorize(lab)[0]
    keys = ["gene", "variant"]
    files = []
    for x, y, data in blocks(i):
        files.append(
            dict(
                start=x, end=y, bytes=len(data), sha256=hashlib.sha256(data).hexdigest()
            )
        )
    pd.DataFrame(files).to_csv(P / (i + "_ranges.csv"), index=False)
    r = rows(i)
    d = r.groupby(keys).size().rename("matches").reset_index()
    v = v.merge(d, on=keys, how="left", validate="1:1").fillna({"matches": 0})
    v.matches = v.matches.astype(int)
    g = v[v.matches == 1].copy()
    assert len(g) > 0 and not g.duplicated(keys).any()
    # Designed without the signed label or numerical AG2 values.
    meta = dict(
        metadata=f.to_dict("records")[0],
        url=U[i],
        test_chromosomes=TEST,
        api="AlphaGenome V2 default ALL_FOLDS per v2.0.0 documentation, inferred, no explicit RPC version or server digest.",
        arm="ctrl only, GSM2560248, upstream 2.1 singlet CD14+ monocytes, seed 7. Both raw time-stamped full control files. No intervention outcomes.",
        ascertainment="Earlier independent Fairfax-indexed candidate list. No use of its group annotations, QTL betas or response contrasts.",
        code=trace,
        all_control=len(src),
        eligible=len(v),
        v46_missing=0,
        matched=len(g),
        absent=int((v.matches == 0).sum()),
        ambiguous=int((v.matches > 1).sum()),
        clusters=g.cluster.nunique(),
        genes=g.gene.nunique(),
        sites=g.variant.nunique(),
        calibration="One-sided 0.025, 95% two-sided intervals. Half-width target 0.14.",
        baseline="Always positive and 0.5, no label sources",
        resolution="1 bp",
        claim="Distance to annotated TSS only. Not a certified training-exposure axis.",
        command="python src/variants.py " + i + " gate",
    )
    for k in ["band", "binary"]:
        stats = []
        for level, t in g.groupby(k):
            a = t.cluster.value_counts()
            stats.append(
                dict(
                    level=level,
                    n=len(t),
                    clusters=len(a),
                    chromosomes=t.c.nunique(),
                    distinct=t.distance.nunique(),
                    ties=len(t) - t.distance.nunique(),
                    minimum=t.distance.min(),
                    maximum=t.distance.max(),
                    median=t.distance.median(),
                    q25=t.distance.quantile(0.25),
                    q75=t.distance.quantile(0.75),
                    similarity=t.sim.mean(),
                    effective=len(t) ** 2 / np.sum(a.to_numpy() ** 2),
                )
            )
        half = 0.98 * np.sqrt(1 / stats[0]["effective"] + 1 / stats[-1]["effective"])
        meta[k] = dict(
            levels=stats,
            expected_half=half,
            sufficient=bool(
                len(stats) == (4 if k == "band" else 2)
                and min(stats[0]["clusters"], stats[-1]["clusters"]) >= 35
                and half <= 0.14
                and np.all(np.diff([j["similarity"] for j in stats]) < 0)
            ),
        )
    if i == "021":
        first = pd.read_csv(D / "609_q.csv")
        overlap = first[first.matches == 1].merge(g, on=keys, validate="1:1")
        meta["replication"] = dict(
            shared_allele_gene=len(overlap),
            shared_sites=len(set(first[first.matches == 1].variant) & set(g.variant)),
            shared_genes=len(set(first[first.matches == 1].gene) & set(g.gene)),
            distinct_study_ids=True,
            note="Different donors, sites and technologies by study lineage. Identical predictions on shared keys, aggregate betas only. No cross-study subject IDs released here.",
        )
    v.to_csv(D / (i + "_q.csv"), index=False)
    v[["rid", "distance", "sim", "band", "binary", "matches", "cluster"]].to_csv(
        P / (i + "_panel.csv"), index=False
    )
    dump(P / (i + "_gate.json"), meta)
    files = [P / (i + x) for x in ["_ranges.csv", "_gate.json", "_panel.csv"]] + [
        Path("spec/discovery.md")
    ]
    if i == "021":
        files.append(Path("spec/variant_replication.md"))
    print(
        i,
        {
            k: meta[k]
            for k in ["eligible", "matched", "absent", "ambiguous", "genes", "clusters"]
        },
        [
            (
                k,
                meta[k]["expected_half"],
                meta[k]["sufficient"],
                [x["n"] for x in meta[k]["levels"]],
            )
            for k in ["band", "binary"]
        ],
    )
    return meta, files


def estimate(v, level):
    groups = sorted(v[level].unique())
    ids = pd.factorize(v.cluster)[0]
    b = np.max(ids) + 1
    w = np.random.default_rng(621).multinomial(b, np.ones(b) / b, size=1999)[:, ids]
    curve = []
    boot = []
    ba = []
    for l in groups:
        ix = v[level].eq(l).to_numpy()
        r = v.loc[ix]
        z = w[:, ix]
        den = z.sum(axis=1)

        def weighted(x):
            return (z @ x.to_numpy()) / np.where(den == 0, np.nan, den)

        values = weighted(r.correct)
        base = weighted(r.positive)
        boot.append(values)
        bal = r.groupby("positive").correct.mean().mean()
        ba.append(bal)
        curve.append(
            dict(
                grouping=level,
                level=l,
                n=len(r),
                clusters=r.cluster.nunique(),
                mean_sim=r.sim.mean(),
                accuracy=r.correct.mean(),
                lo=np.nanquantile(values, 0.025),
                hi=np.nanquantile(values, 0.975),
                positive_baseline=r.positive.mean(),
                base_lo=np.nanquantile(base, 0.025),
                base_hi=np.nanquantile(base, 0.975),
                chance=0.5,
                balanced=bal,
            )
        )
    delta = boot[0] - boot[-1]
    lo, hi = np.nanquantile(delta, [0.025, 0.975])
    if "c" not in v:
        return curve, dict(
            gap=curve[0]["accuracy"] - curve[-1]["accuracy"],
            lo=lo,
            hi=hi,
            half=(hi - lo) / 2,
            balanced=ba[0] - ba[-1],
        )
    drops = []
    for c in sorted(v.c.unique()):
        s = v[v.c != c].groupby(level).correct.mean()
        if groups[0] in s and groups[-1] in s:
            drops.append(s[groups[0]] - s[groups[-1]])
    return curve, dict(
        gap=curve[0]["accuracy"] - curve[-1]["accuracy"],
        lo=lo,
        hi=hi,
        half=(hi - lo) / 2,
        balanced=ba[0] - ba[-1],
        min_chr_delete=min(drops),
        max_chr_delete=max(drops),
        n_chr_deletes=len(drops),
    )


def score(i, meta):
    v = pd.read_csv(D / (i + "_q.csv")).query("matches==1")
    s = archive(True)
    p = v.merge(
        s[["rid", "dn_lfc", "variant", "gene"]],
        on=["rid", "variant", "gene"],
        validate="1:1",
    )
    m = rows(i, True)
    p = p.merge(m, on=["gene", "variant"], validate="1:1")
    assert len(p) == len(v)
    good = np.isfinite(p.dn_lfc) & np.isfinite(p.beta)
    out = dict(
        nonfinite_model=int((~np.isfinite(p.dn_lfc)).sum()),
        nonfinite_label=int((~np.isfinite(p.beta)).sum()),
    )
    a = p[good].copy()
    a["positive"] = 0.5 + 0.5 * np.sign(a.beta)
    a["correct"] = 0.5 + 0.5 * np.sign(a.beta) * np.sign(a.dn_lfc)
    overall, stats = estimate(a.assign(all=1), "all")
    out["overall"] = overall[0]
    out["model_ties"] = int(a.dn_lfc.eq(0).sum())
    out["measured_ties"] = int(a.beta.eq(0).sum())
    out["n"] = len(a)
    curves = []
    for key in ["band", "binary"]:
        curve, k = estimate(a, key)
        k["precision"] = bool(meta[key]["sufficient"] and k["half"] <= 0.14)
        k["rule"] = (
            "descriptive"
            if not k["precision"]
            else (
                "below_margin"
                if k["hi"] < 0.1
                else "supported"
                if k["lo"] > 0.1 and k["balanced"] > 0 and k["min_chr_delete"] > 0
                else "inconclusive"
            )
        )
        out[key] = k
        curves += curve
    a[["rid", "cluster", "band", "binary", "correct", "positive"]].to_csv(
        R / (i + "_scores.csv"), index=False
    )
    pd.DataFrame(curves).to_csv(R / (i + "_curve.csv"), index=False)
    dump(R / (i + "_metrics.json"), out)
    evidence(
        "after_" + i,
        [R / (i + x) for x in ["_scores.csv", "_metrics.json", "_curve.csv"]],
    )
    print(out)


if __name__ == "__main__":
    i = sys.argv[1]
    m, files = qualified(i)
    evidence("before_" + i, files)
    if sys.argv[2] == "score":
        score(i, m)
