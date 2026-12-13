"""Recover cache keys, independently resolve the model split and trace reference records."""

import ast, gzip, json, pickle, re
import numpy as np, pandas as pd, h5py
from sources import D, P, verify, dump, BOR, S2, AG

BEN = D / "s2f"


def load(name, compressed=False):
    class Restricted(pickle.Unpickler):
        def find_class(self, m, n):
            if m.split(".")[0] in ("builtins", "numpy", "pandas") and n in (
                "DataFrame BlockManager _unpickle_block _frombuffer dtype slice _reconstruct ndarray _new_Index Index RangeIndex scalar".split()
            ):
                return super().find_class(m, n)
            raise ValueError(m, n)

    verify([name])
    with (gzip.open if compressed else open)(D / name, "rb") as f:
        return Restricted(f).load()


def parse(v):
    cache = D / f"annot{v}.tsv"
    if not cache.exists():
        lines = []
        with gzip.open(D / f"{v}.gtf.gz", "rt") as f:
            for line in f:
                if line.startswith("#") or "\tgene\t" not in line:
                    continue
                q = line.split("\t")
                if q[2] != "gene":
                    continue
                a = dict(re.findall(r'(\S+) "([^"]*)"', q[8]))
                lines.append(
                    [
                        a["gene_id"].split(".")[0],
                        q[0],
                        a["gene_name"],
                        int(q[3]) - 1,
                        int(q[4]),
                        q[6],
                        a["gene_type"],
                    ]
                )
        pd.DataFrame(
            lines, columns=["gene", "chrom", "name", "start", "end", "strand", "kind"]
        ).to_csv(cache, sep="\t", index=False)
    return pd.read_csv(cache, sep="\t", keep_default_na=False)


def varids(h):
    g = h["var"]
    return g[g.attrs["_index"]].asstr()[:]


def getcat(h, n):
    a = h[n]
    if isinstance(a, h5py.Dataset):
        return a.asstr()[:] if a.dtype.kind in ("O", "S") else a[:]
    c = a["categories"]
    vals = c.asstr()[:] if c.dtype.kind in ("O", "S") else c[:]
    return np.asarray(pd.Categorical.from_codes(a["codes"][:], categories=vals))


def contexts():
    c = pd.read_csv(BEN / "ag2_bench/celltype_map.tsv", sep="\t")
    assert (
        c.celltype.tolist() == sorted(c.celltype)
        and c.condition.is_unique
        and len(c) == 21
    )
    assert (
        c.sc_gene_expression.eq("observed").all()
        and c.condition.str.startswith("UBERON:0002371_CL:").all()
    )
    if (D / "celltype_fixed.pq").exists():
        verify(["celltype_fixed.pq"])
        order = (
            pd.read_parquet(D / "celltype_fixed.pq", columns=["celltype"])
            .sort_values("celltype")
            .celltype.tolist()
        )
        assert c.celltype.tolist() == order
    else:
        raise FileNotFoundError("celltype_fixed.pq")
    return c


def split():
    client = (D / "client.py").read_text()
    split = (D / "intervals.py").read_text()
    val, test = re.search(
        r"FOLD_1: .*?holding out .(fold\d). \(valid\) and\s+.(fold\d).", client
    ).groups()
    for k, fold in [("_VALID_FOLD", val), ("_TEST_FOLD", test)]:
        group = split.split(k + " = immutabledict.immutabledict(")[1].split(")")[0]
        assert ast.literal_eval(group)[1] == fold
    assert (
        BOR in split
        and "dna_client.ModelVersion.FOLD_1: 1" in split
        and "all_folds.remove(fold)" in split
    )
    checks = {
        "ag2_bench/ag2_common.py": [
            "from alphagenome.models.v2 import dna_client",
            "model_version=dna_client.ModelVersion[model]",
        ],
        "ag2_bench/run_ag2.py": [
            "C.client(a.model)",
            "{a.arm}-{a.model}",
            "condition=cond[c]",
            "SC_GENE_EXPRESSION",
            "o.sc_gene_expression",
        ],
        "ag2_bench/compare_ag2.py": [
            "ref-FOLD_1",
            "wid_of.get(x) == wid",
            "val[r, cache[k]].mean()",
            '== "observed"',
        ],
        "fold4/compare_folds.py": [
            'a.endswith("FOLD_1")',
            'G.bolero_fold.astype(str) == "4"',
            "np.isfinite(P).all(1)",
            "idx = np.where(mask)[0]",
            'lp=r["lp"].astype(np.float32)',
            "r4=r4",
        ],
        "scooby_bench/score.py": [
            "np.log2(cpm(P) + 1)",
            "x / x.sum(0, keepdims=True) * 1e6",
        ],
        "fold4/prep_fold4.py": [
            "val_gene_sequences.csv",
            "G.to_pickle",
            "np.expm1(ref.reindex(G.gene_id)",
        ],
        "scooby_bench/run_scooby.py": [
            'sort_values("celltype")',
            "celltypes=np.array(CT)",
        ],
    }
    assert (
        "model_version=self._model_version" in client and "model_version.name" in client
    )
    for path, parts in checks.items():
        for x in parts:
            assert x in (BEN / path).read_text(), (path, x)
    bed = pd.read_csv(D / "bor.gz", sep="\t", names=["chrom", "s", "e", "fold"])
    assert (
        set(bed.fold) == {f"fold{i}" for i in range(8)}
        and (bed.e - bed.s).eq(196608).all()
    )
    bed["role"] = bed.fold.map({val: "valid", test: "test"}).fillna("train")
    bed["mid"] = (bed.s + bed.e) // 2
    return bed


def link():
    # Ascertainment metadata only. No target-model scores or labels used as keys.
    z = load("s2f/fold4/cache/scores_rna.pkl")
    v = pd.read_csv(
        D / "val_gene_sequences.csv",
        sep="\t",
        names=["chrom", "u", "v", "name", "strand32"],
        keep_default_na=False,
    )
    v["idx"] = v.index
    cand = v.merge(parse(32), how="left", on=["chrom", "name"], sort=False)
    assert cand.gene.notna().all() and cand.idx.is_monotonic_increasing
    ref = load("ref.gz", True)
    x = np.expm1(cand.gene.map(ref).to_numpy(float))
    c = z["r4"]["average"]["lp"]
    assert (
        np.array_equal(c, np.repeat(c[:, 0:1], 21, axis=1)) and "ref-FOLD_1" in z["r4"]
    )
    assert z["n4"][0] == len(c) == 2712
    y = np.exp2(c[:, 0].astype(float)) - 1

    # All possible scale factors for the first row, given subsequence order.
    # Test all of them on the first 24 rows with broad numerical tolerance.
    def walk(hits):
        pos = -1
        path = []
        for row in hits:
            have = np.flatnonzero(row[pos + 1 :])
            if not len(have):
                break
            pos += int(have[0]) + 1
            path.append(pos)
        return np.array(path, dtype=int)

    gap = len(x) - len(y)
    a = np.log(y)
    b = np.log(x)
    scales = np.unique(a[0] - b[: gap + 1])
    scales = scales[np.isfinite(scales)]
    valid = []
    for s in scales:
        H = abs(a[:24, None] - b[None, : gap + 24] - s) < 1e-5
        if len(walk(H)) == 24:
            valid.append(s)
    assert len(valid) == 1
    H = abs(a[:, None] - b[None, :] - valid[0]) < 1e-5
    left = walk(H)
    right = len(x) - 1 - walk(H[::-1, ::-1])[::-1]
    assert len(left) == len(y) and np.array_equal(left, right)
    assert np.array_equal(
        np.log2(1 + x[left] * 1e6 / x[left].sum()).astype("f4"), c[:, 0]
    )
    m = cand.iloc[left].copy().reset_index(drop=True)
    assert m.gene.is_unique and m.idx.is_unique and m.chrom.notna().all()
    m["row"] = m.index
    m["unique_name"] = ~m.idx.isin(cand.idx[cand.idx.duplicated(False)])
    log = dict(
        scooby=len(v),
        candidates=len(cand),
        cache=len(y),
        candidate_scales=len(scales),
        scales_after24=len(valid),
        earliest_latest_conflicts=int((left != right).sum()),
        exact_float32_replay=len(left),
        ambiguous_name=int((~m.unique_name).sum()),
        cache_only_roles="r4.average.lp used for identification only. r3 excluded. No lt/dt labels or cells predictions used.",
    )
    return m, log


def annotate(g, bed):
    g = g.copy().reset_index(drop=True)
    for k in ("test", "valid", "train"):
        g[k] = -1
    g["clearance"] = 10**10
    g["nearest"] = -1
    for c, d in g.groupby("chrom"):
        B = bed[bed.chrom == c]
        s = d.start.to_numpy()
        e = d.end.to_numpy()
        for role in ("test", "valid", "train"):
            r = B[B.role == role].sort_values("s")
            if not len(r):
                continue
            # Furthest-right envelope starting before the gene. Intervals are equal width.
            j = np.searchsorted(r.s, s, "right") - 1
            ok = (j >= 0) & (e <= r.e.to_numpy()[j])
            g.loc[d.index, role] = np.where(ok, r.index.to_numpy()[j], -1)
            if role == "train":
                # Distance to nearest padded training window, including pretraining shifts.
                m = r.mid.to_numpy()
                ix = np.searchsorted(m, (s + e) / 2)
                cand = np.stack(
                    [np.clip(ix - 1, 0, len(m) - 1), np.minimum(ix, len(m) - 1)]
                )
                dist = np.maximum(s - m[cand], m[cand] - e) - 524288 - 1024
                closest = cand[dist.argmin(axis=0), np.arange(len(ix))]
                g.loc[d.index, "clearance"] = dist.min(axis=0)
                g.loc[d.index, "nearest"] = r.index.to_numpy()[closest]
    return g


def construct():
    required = [
        k
        for k in json.loads((P / "inputs.json").read_text())
        if k.startswith("s2f/")
        or k
        in [
            "cells.pkl",
            "mc.h5ad",
            "infer.py",
            "ref.gz",
            "bor.gz",
            "intervals.py",
            "client.py",
            "32.gtf.gz",
            "46.gtf.gz",
            "val_gene_sequences.csv",
        ]
    ]
    verify(required)
    bed = split()
    c = contexts()
    m, meta = link()
    v = parse(46)
    clean = v[~v.gene.duplicated(False)]
    use = m[
        ["gene", "row", "idx", "chrom", "unique_name", "strand", "start", "end"]
    ].merge(
        clean,
        on=["gene", "chrom", "strand"],
        how="left",
        suffixes=["32", ""],
        validate="1:1",
    )
    g = annotate(
        use.dropna(subset=["start", "end"]).astype({"start": int, "end": int}), bed
    )
    g["block"] = g.chrom + "_" + (g.start // 2000000).astype(str)
    g["strict"] = (
        (g.test >= 0)
        & (g.valid < 0)
        & (g.train < 0)
        & g.unique_name
        & (g.clearance >= 1048576)
        & ((g.start - g.start32).abs() < 196608)
        & ((g.end - g.end32).abs() < 196608)
    )
    # Require the official test-centered 1 Mb interval and the benchmark input (conservative bound)
    # both clear training windows. With 1 Mb clearance the official test window is also clear.
    g["coding"] = g.kind.eq("protein_coding")
    g["main"] = g.strict & g.coding
    meta.update(
        v46_missing_or_ambiguous=len(use) - len(g),
        in_train_window=int((g.clearance <= 0).sum()),
        inside_test_core=int((g.test >= 0).sum()),
        strict=int(g.strict.sum()),
        main=int(g.main.sum()),
        main_blocks=g[g.main].block.nunique(),
        main_chromosomes=g[g.main].chrom.nunique(),
    )
    g.to_csv(D / "link.csv", index=False)
    # External proxy measurements restricted to training *coordinates*. Not asserting exact training counts.
    with h5py.File(D / "mc.h5ad") as h:
        ids = pd.DataFrame(dict(gene=varids(h)))
        ids["col"] = ids.index
        obs = pd.DataFrame(
            dict(mc=getcat(h, "obs/_index"), sub=getcat(h, "obs/subclass"))
        )
    cell = load("cells.pkl")
    assert (
        cell.index.is_unique
        and obs.mc.is_unique
        and set(cell.mc) == set(obs.mc)
        and ids.gene.is_unique
    )
    mm = cell.groupby("mc").sub.agg(["nunique", "first"]).reindex(obs.mc)
    mapper = ast.literal_eval(
        (D / "infer.py").read_text().split("SUB2CT = ")[1].split("}")[0] + "}"
    )
    assert set(mapper.values()) == set(c.celltype)
    obs["ct"] = obs["sub"].map(mapper)
    obs["pure"] = mm["nunique"].to_numpy() == 1
    assert (
        obs.loc[obs.pure, "sub"].to_numpy() == mm["first"].to_numpy()[obs.pure]
    ).all()
    kept = obs[obs.pure & obs.ct.notna()].copy()
    assert set(kept.ct) == set(c.celltype)
    ext = annotate(ids.merge(clean, on="gene", how="inner", validate="1:1"), bed)
    tr = ext[
        (ext.train >= 0)
        & (ext.valid < 0)
        & (ext.test < 0)
        & ext.kind.eq("protein_coding")
    ].copy()
    assert len(tr) > 5000 and set(tr.gene).isdisjoint(g[g.strict].gene)
    assert bed.loc[tr.train].role.eq("train").all()
    tr[["gene", "col", "chrom", "start", "end", "train"]].to_csv(
        P / "reference_genes.csv.gz",
        index=False,
        compression={"method": "gzip", "mtime": 0},
    )
    kept[["mc", "ct"]].to_csv(P / "metacells.csv", index_label="row")
    g[
        [
            "row",
            "idx",
            "gene",
            "chrom",
            "start",
            "end",
            "train",
            "valid",
            "test",
            "nearest",
            "clearance",
            "block",
            "strict",
            "coding",
            "main",
        ]
    ].to_csv(
        P / "cache_map.csv.gz", index=False, compression={"method": "gzip", "mtime": 0}
    )
    c[["celltype", "condition"]].to_csv(P / "conditions.csv", index=False)
    info = dict(
        binding={
            "repository_commit": S2,
            "api_client_tag": "v2.0.0",
            "client_commit": AG,
            "borzoi_commit": BOR,
            "model": "DeepMind V2 ModelVersion.FOLD_1, joint valid fold3 and test fold4, reference SC_GENE_EXPRESSION",
            "path": "fold4/cache/scores_rna.pkl → r4 → ref-FOLD_1 → lp; ordered by Scooby, track preference by strand, observed then matched protocol, remaining tracks averaged",
            "evidence": "Source assertions in src/linkage.py. Gayoso et al. Data splits, training stages, Supplementary Table 1. FOLD_1 is identified by API contract. No server build digest, per-request logs, final track files or exact sampled training examples.",
        },
        counts=bed.groupby(["role", "fold"])
        .size()
        .unstack(fill_value=0)
        .to_dict("index"),
        genes=meta,
        reference=dict(
            metacells=len(obs),
            cell_members=len(cell),
            pure_mapped=len(kept),
            mixed=int((~obs.pure).sum()),
            unmapped_pure=int((obs.pure & obs.ct.isna()).sum()),
            cells_in_used_metacells=int(cell.mc.isin(kept.mc).sum()),
            missing_mc=0,
            all_features=len(ids),
            unmapped_or_nonunique=len(ids) - len(ext),
            source_genes=len(tr),
            holdout_used=0,
            excluded=len(ids) - len(tr),
            entries=len(kept) * len(tr),
            rule="Only pure mapped metacells × protein-coding genes contained in a train core, neither holdout. External reprocessing, no claim of identity to training responses.",
        ),
        commands="python src/linkage.py then python src/panel.py A and B",
    )
    dump(P / "split_audit.json", info)
    print(meta, info["reference"])
    return g, tr, kept, c


if __name__ == "__main__":
    construct()
