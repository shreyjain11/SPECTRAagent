"""Reconstruct scored row keys and audit eligibility using source metadata only."""

from __future__ import annotations
import ast
from collections import Counter
import joblib
import networkx as nx
import numpy as np
import pandas as pd
import pyarrow.compute as pc
import pyarrow.feather as feather
from common import CACHE, E, dump, get, sha


def annotation():
    table = feather.read_table(
        get("gencode.feather"),
        columns=[
            "Chromosome",
            "Start",
            "End",
            "gene_id",
            "gene_name",
            "Strand",
            "Feature",
        ],
        memory_map=True,
    )
    t = (
        table.filter(pc.equal(table["Feature"], "gene"))
        .to_pandas()
        .rename(
            columns={
                "Chromosome": "chrom",
                "Start": "start",
                "End": "end",
                "Strand": "strand",
            }
        )
    )
    t["gene_id"] = t.gene_id.str.split(".").str[0]
    t = t[t.chrom.str.fullmatch("chr([1-9]|1[0-9]|2[0-2]|X|Y)")].copy()
    t = t[~t.gene_id.duplicated(keep=False)].set_index("gene_id")
    t["tss"] = np.where(t.strand.eq("+"), t.start, t.end - 1)
    return t


def blood():
    b = pd.read_csv(
        get("gtex.gct.gz"), sep="\t", skiprows=2, usecols=["Name", "Whole Blood"]
    )
    b["gene_id"] = b.Name.str.split(".").str[0]
    return b[~b.gene_id.duplicated(keep=False)].set_index("gene_id")["Whole Blood"]


def splits():
    code = get("client_folds.py").read_text()

    def assignments(key):
        node = next(
            a
            for a in ast.parse(code).body
            if isinstance(a, ast.Assign) and a.targets[0].id == key
        )
        return ast.literal_eval(node.value.args[0])

    val, test = assignments("_VALID_FOLD")[1], assignments("_TEST_FOLD")[1]
    names = pd.read_csv(
        get("ag_regions.bed.gz"),
        sep="\t",
        header=None,
        names=["chrom", "start", "end", "fold"],
    )
    assert (names.end - names.start).eq(196608).all() and (val, test) == (
        "fold3",
        "fold4",
    )
    return names, val, test


def template(fold, ann):
    if fold == 3:
        g = pd.read_pickle(get("genes.pkl"))
        t = (
            g[g["set"].eq("S") & g.bolero_fold.astype(str).eq("3")][
                ["gene_id", "gene_name", "Chromosome"]
            ]
            .copy()
            .rename(columns={"Chromosome": "chrom"})
        )
    else:
        f = pd.read_csv(
            get("val_genes.tsv"),
            sep="\t",
            header=None,
            names=["chrom", "s", "e", "gene_name", "strand"],
        )
        # Retain source order. Ensembl names can change between the source and AG2 annotations.
        attrs = pd.read_csv(
            get("attrs32.gz"),
            sep="\t",
            header=None,
            usecols=[0, 1],
            names=["gene_id", "gene_name"],
        ).drop_duplicates()
        attrs["gene_id"] = attrs.gene_id.str.split(".").str[0]
        ids = attrs.merge(
            ann.reset_index()[["gene_id", "chrom"]], on="gene_id", how="inner"
        ).drop_duplicates()
        t = f.merge(ids, on=["gene_name", "chrom"], how="left")
    t = t.reset_index(drop=True)
    return t


def link(fold, z, ann, reference):
    # The cache producer strips row keys after masking. Its separate cell-blind background
    # is a normalized, repeated vector, independently archived in its original ID space.
    t = template(fold, ann)
    n = len(t)
    a = z["r" + str(fold)]["average"]["lp"]
    assert np.all(a == a[:, :1])
    y = np.expm1(np.asarray(t.gene_id.map(reference), float))
    x = np.expm1(a[:, 0].astype(float) * np.log(2))
    ratios = np.log(x[: min(150, len(x)), None] / y[None, : min(350, n)])
    modal, count = Counter(np.round(ratios[np.isfinite(ratios)], 4)).most_common(1)[0]
    near = ratios[np.isfinite(ratios) & (abs(ratios - modal) < 0.00009)]
    scale = np.exp(np.median(near))
    expected = np.log2(1 + scale * y)
    candidates = [np.where(abs(expected - v) < 0.000015)[0] for v in a[:, 0]]
    # Unique anchors must preserve publication order. Ambiguous ties may be resolved only by flanking row order.
    prev, nxt = -1, n
    lower = []
    upper = []
    for v in candidates:
        lower.append(prev)
        if len(v) == 1:
            prev = int(v[0])
    for v in reversed(candidates):
        upper.append(nxt)
        if len(v) == 1:
            nxt = int(v[0])
    out = []
    for i, (c, lo, hi) in enumerate(zip(candidates, lower, reversed(upper))):
        valid = c[(c > lo) & (c < hi)]
        if len(valid) == 1:
            j = int(valid[0])
            out.append(
                (i, t.iloc[j].gene_id, "verified", j, float(abs(expected[j] - a[i, 0])))
            )
        else:
            out.append(
                (i, None, "ambiguous" if len(valid) > 1 else "unmapped", -1, None)
            )
    p = pd.DataFrame(
        out,
        columns=[
            "cache_row",
            "gene_id",
            "linkage",
            "template_index",
            "link_abs_log2_error",
        ],
    )
    u = p.query("linkage=='verified'")
    assert u.template_index.is_monotonic_increasing and u.gene_id.is_unique
    return p, dict(
        fold=fold,
        cache_rows=len(a),
        template_rows=n,
        scale=float(scale),
        matching_modal_votes=count,
        linkage=p.linkage.value_counts().to_dict(),
        max_absolute_log2_error=float(u.link_abs_log2_error.max()),
    )


def gate_genes(b_features=None):
    ann = annotation()
    baseline = blood()
    b = set(b_features) if b_features is not None else set()
    score_path = get("scores_rna.pkl")
    assert (
        sha(score_path)
        == "75875705cfe0d4bca17d04d553d72def2cdaa0f4e5d33650271c155b120637a5"
    )
    z = pd.read_pickle(score_path)
    refs = joblib.load(get("pbref.gz"))
    bed, val, test = splits()
    frames = []
    linkage = []
    for label, fold, group in [("A", 3, val), ("B", 4, test)]:
        p, log = link(fold, z, ann, refs)
        linkage.append(log)
        p["panel"] = label
        p = p.join(ann[["chrom", "start", "end", "tss"]], on="gene_id")
        p["gtex_blood_tpm"] = p.gene_id.map(baseline)
        p["central_fold"] = False
        p["training_window_overlap"] = False
        for chrom, rows in p.dropna(subset=["chrom"]).groupby("chrom"):
            be = bed[bed.chrom == chrom]
            centers = np.sort(((be.start + be.end) // 2)[~be.fold.isin([val, test])])
            overlaps = np.searchsorted(
                centers, rows.end + 524288, side="left"
            ) > np.searchsorted(centers, rows.start - 524288, side="right")
            p.loc[rows.index, "training_window_overlap"] = overlaps
            h = be[be.fold == group]
            hits = np.searchsorted(
                np.sort(h.start), rows.tss, side="right"
            ) > np.searchsorted(np.sort(h.end), rows.tss, side="right")
            p.loc[rows.index, "central_fold"] = hits
        p["exclusion"] = np.select(
            [
                p.linkage.ne("verified"),
                p.chrom.isna(),
                ~p.chrom.fillna("").str.fullmatch("chr[0-9]+"),
                p.gtex_blood_tpm.isna(),
                p.training_window_overlap,
                ~p.central_fold,
            ],
            [
                "row_key",
                "annotation",
                "nonautosome",
                "baseline_missing",
                "training_flank",
                "outside_central_fold",
            ],
            default="included",
        )
        if label == "B" and b_features is not None:
            p.loc[p.exclusion.eq("included") & ~p.gene_id.isin(b), "exclusion"] = (
                "absent_B_feature"
            )
        if label == "B":
            a = frames[0].query("eligible")
            for chrom, sub in p[p.exclusion.eq("included")].groupby("chrom"):
                other = a[a.chrom == chrom]
                touch = np.searchsorted(
                    np.sort(other.start), sub.end + 1000000, side="left"
                ) > np.searchsorted(
                    np.sort(other.end), sub.start - 1000000, side="right"
                )
                p.loc[sub.index[touch], "exclusion"] = "within_1Mb_of_A"
        p["eligible"] = p.exclusion.eq("included")
        p["block"] = (
            p.chrom.fillna("unknown")
            + "_"
            + (p.tss.fillna(0).astype(int) // 5000000).astype(str)
        )
        frames.append(p)
    return pd.concat(frames, ignore_index=True), linkage


def ontology():
    graph = nx.Graph()
    for block in get("cl.obo").read_text().split("[Term]")[1:]:
        lines = block.split("\n[")[0].splitlines()
        ids = [l[4:] for l in lines if l.startswith("id: CL:")]
        if not ids or "is_obsolete: true" in lines:
            continue
        graph.add_node(ids[0])
        graph.add_edges_from(
            (ids[0], l.split()[1]) for l in lines if l.startswith("is_a: CL:")
        )
    return graph


def gate_pairs():
    ref = pd.read_csv(get("reference_conditions.tsv"), sep="\t")
    assert len(ref) == 21 and ref.condition.is_unique
    # Check the order passed to the API and compare against the server-resolved condition table.
    module = ast.parse(get("model_access.py").read_text())
    ct = next(
        ast.literal_eval(n.value)
        for n in module.body
        if isinstance(n, ast.Assign)
        and isinstance(n.targets[0], ast.Name)
        and n.targets[0].id == "CANDIDATES"
    )
    assert list(ct) == list(ref.celltype)
    assert all(
        row.condition.split("_")[-1] in ct[row.celltype]
        and row.sc_gene_expression == "observed"
        for row in ref.itertuples()
    )
    graph = ontology()
    support = pd.read_csv(E / "b_cell_support.tsv", sep="\t")
    donors = support[support.cells >= 40].groupby("target").donor.nunique()
    out = []
    for p, targets in [
        ("A", ref.condition.str.split("_").str[-1]),
        ("B", support.target.drop_duplicates().sort_values()),
    ]:
        for t in targets:
            for i, row in enumerate(ref.itertuples()):
                source = row.condition.split("_")[-1]
                d = (
                    nx.shortest_path_length(graph, t, source)
                    if t in graph and source in graph
                    else None
                )
                band = (
                    -1
                    if d is None
                    else 0
                    if d <= 2
                    else 1
                    if d <= 4
                    else 2
                    if d <= 6
                    else 3
                )
                out.append(
                    [
                        p,
                        t,
                        row.condition,
                        i,
                        d,
                        band,
                        0 if p == "A" else int(donors.get(t, 0)),
                    ]
                )
    pairs = pd.DataFrame(
        out,
        columns=[
            "panel",
            "target",
            "source",
            "source_index",
            "distance",
            "band",
            "donors",
        ],
    )
    pairs["eligible"] = pairs.groupby(["panel", "target"]).band.transform(
        lambda v: set(v) == {0, 1, 2, 3}
    ) & ((pairs.panel == "A") | (pairs.donors >= 4))
    return pairs


def main():
    features = pd.read_csv(CACHE / "b_features.tsv", sep="\t").gene_id
    p, link = gate_genes(features)
    pairs = gate_pairs()
    p.to_csv(
        E / "expression_gene_panel.tsv.gz",
        sep="\t",
        index=False,
        compression={"method": "gzip", "mtime": 0},
    )
    pairs.to_csv(E / "expression_pairs.tsv", sep="\t", index=False)
    out = {}
    for panel in ["A", "B"]:
        allgenes = p[p.panel == panel]
        g = allgenes[allgenes.eligible]
        xy = pairs[(pairs.panel == panel) & pairs.eligible]
        w = g.block.value_counts()
        effective = float(w.sum() ** 2 / (w * w).sum())
        donors = (
            pd.read_csv(E / "b_cell_support.tsv", sep="\t") if panel == "B" else None
        )
        nd = (
            int(
                donors[
                    (donors.cells >= 40) & donors.target.isin(xy.target)
                ].donor.nunique()
            )
            if panel == "B"
            else None
        )
        levels = []
        for band, rows in xy.groupby("band"):
            levels.append(
                dict(
                    band=int(band),
                    pairs=len(rows),
                    targets=rows.target.nunique(),
                    sources=rows.source.nunique(),
                    min=int(rows.distance.min()),
                    mean=float(rows.distance.mean()),
                    max=int(rows.distance.max()),
                    counts={
                        str(k): int(v)
                        for k, v in rows.distance.value_counts().sort_index().items()
                    },
                )
            )
        out[panel] = dict(
            genes=len(g),
            exclusions=allgenes.exclusion.value_counts().to_dict(),
            chromosomes=g.chrom.nunique(),
            blocks=len(w),
            effective_blocks=effective,
            targets=xy.target.nunique(),
            source_conditions=xy.source.nunique(),
            independent_donors=nd,
            levels=levels,
            all_training_flank_overlaps=int(g.training_window_overlap.sum()),
            baseline_unmapped=int(g.gtex_blood_tpm.isna().sum()),
            passed=bool(
                len(g) >= 700
                and len(w) >= 75
                and effective >= 45
                and xy.target.nunique() >= 12
                and len(levels) == 4
                and (nd is None or nd >= 6)
            ),
        )
    codechecks = {
        "API_namespace": "from alphagenome.models.v2 import dna_client"
        in get("predict_ref.py").read_text(),
        "version_passing": "model_version=dna_client.ModelVersion[model]"
        in get("model_access.py").read_text(),
        "ref_arm": "condition=cond[c]" in get("predict_ref.py").read_text(),
        "packed_arrays": all(
            s in get("pack.py").read_text()
            for s in [
                'a.endswith("FOLD_1")',
                'lp=r["lp"]',
                'lt=r["lt"]',
                "idx = np.where(mask)",
            ]
        ),
        "published_checkpoint_split": all(
            s in get("faq.md").read_text() for s in ["FOLD_1", "fold3", "fold4"]
        ),
    }
    assert all(codechecks.values()), codechecks
    assert not set(p.query("eligible and panel=='A'").gene_id) & set(
        p.query("eligible and panel=='B'").gene_id
    )
    dump(
        E / "split_audit.json",
        dict(
            panels=out,
            row_linkage=link,
            source_checks=codechecks,
            checkpoint="alphagenome.models.v2 ModelVersion.FOLD_1, distilled student, reference lookup. Cache producer client 2.0.0. Serving-weight digest unavailable.",
            training_folds=[0, 1, 2, 5, 6, 7],
            validation_fold=3,
            test_fold=4,
            checkpoint_revision_gap="Served weights inaccessible. Evidence binds the named model version via the archived calls, packer, interval rules and independent assay metadata. No fresh inference.",
            eligible_sources={
                "reference_conditions": 21,
                "training_response_rows_used_for_axis_or_baseline": 0,
                "external_baseline": "GTEx v8 Whole Blood donor-median TPM, one lookup per eligible Ensembl gene",
                "background_linkage": "GSE194122-derived background used solely to restore anonymous row IDs in source order; no expression outcome used for distances, binning or baseline",
            },
            command="python scripts/b_cells.py metadata && python scripts/panel.py",
            hashes={
                n: sha(get(n))
                for n in [
                    "scores_rna.pkl",
                    "client_folds.py",
                    "ag_regions.bed.gz",
                    "reference_conditions.tsv",
                    "conditions_upstream.py",
                    "pack.py",
                    "assemble.py",
                    "predict_ref.py",
                    "model_access.py",
                    "faq.md",
                    "pbref.gz",
                    "genes.pkl",
                    "val_genes.tsv",
                    "cl.obo",
                    "gtex.gct.gz",
                ]
            },
        ),
    )
    print(
        {
            k: {
                j: v[j]
                for j in [
                    "genes",
                    "blocks",
                    "effective_blocks",
                    "targets",
                    "independent_donors",
                    "passed",
                ]
            }
            for k, v in out.items()
        }
    )


if __name__ == "__main__":
    main()
