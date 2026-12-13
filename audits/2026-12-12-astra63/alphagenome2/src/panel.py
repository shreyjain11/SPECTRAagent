"""Metadata first. This module never reads cohort X values or ref-FOLD_1 performance."""

import sys, json, hashlib, datetime
from pathlib import Path
import numpy as np, pandas as pd, h5py
from scipy.stats import rankdata, t
from sources import D, P, verify, dump, sha
from linkage import construct, varids, getcat

R = Path("results")


def ident(s):
    return hashlib.sha256(str(s).encode()).hexdigest()


def hashrecords(x):
    return ident("\n".join(map(str, x)))


def evidence(stage, files):
    dest = P / ("receipt_" + stage + ".json")
    row = dict(
        utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        sha256={str(x): sha(x) for x in files},
    )
    if not dest.exists():
        dump(dest, row)
    else:
        assert row["sha256"] == json.loads(dest.read_text())["sha256"], stage


def sim(x):
    return np.corrcoef(np.log1p(x * 1e6 / x.sum(axis=1, keepdims=True)))


def reference(tr, mm, c):
    with h5py.File(D / "mc.h5ad") as f:
        assert np.array_equal(getcat(f, "obs/_index")[mm.index], mm.mc)
        assert np.array_equal(varids(f)[tr.col], tr.gene)
        raw = f["X"][:][mm.index][:, tr.col.to_numpy()].astype(float)
    assert np.isfinite(raw).all() and np.all(raw >= 0) and not np.any(raw % 1)
    ct = c.celltype.tolist()
    group = mm.ct.map(ct.index).to_numpy()
    agg = lambda x: np.stack([x[group == k].sum(axis=0) for k in range(21)])
    a = agg(raw)
    chrom = tr.chrom.map(lambda x: int(ident(x), 16) % 2).to_numpy()
    M = [sim(a), sim(a[:, chrom == 0]), sim(a[:, chrom == 1])]
    m = []
    for j, target in enumerate(ct):
        ix = np.delete(np.arange(21), j)
        ranks = [rankdata(-np.round(arr[j, ix], 4), method="average") for arr in M]
        for k, s in enumerate(ix):
            rec = dict(target=target, source=ct[s], ti=j, si=s)
            for f, ma, rr in zip(["", "_left", "_right"], M, ranks):
                rec["sim" + f] = ma[j, s]
                rec["rank" + f] = rr[k]
                rec["level" + f] = int(np.ceil(rr[k] / 4))
            m.append(rec)
    return pd.DataFrame(m), raw, group


def match(p, h):
    fields = pd.read_csv("spec/mapping.csv", dtype=str)
    lut = {
        "CL:" + code: row.target
        for _, row in fields.iterrows()
        for code in row[p].split("|")
    }
    o = pd.DataFrame(
        {
            k: getcat(h, "obs/" + k)
            for k in [
                "cell_type_ontology_term_id",
                "disease_ontology_term_id",
                "donor_id",
                "observation_joinid",
            ]
        }
    )
    o["cell"] = getcat(h, "obs/" + h["obs"].attrs["_index"])
    o["study"] = getcat(h, "obs/Study") if p == "A" else "GSE308956"
    eligible = o.disease_ontology_term_id.eq("PATO:0000461")
    if p == "A":
        eligible &= getcat(h, "obs/Sorting") == "Bulk"
        assert set(o.loc[eligible, "study"]) == {"HCA_BM", "Oetjen2018", "Granja2019"}
    else:
        assert np.array_equal(eligible.to_numpy(), getcat(h, "obs/CHIP") == "NC")
        eligible &= np.isin(
            getcat(h, "obs/LibraryType"), ["Mature Immune", "Hematopoietic Progenitor"]
        )
    o["target"] = o.cell_type_ontology_term_id.map(lut)
    assert o.cell.is_unique and o.observation_joinid.is_unique
    mapped = o[eligible & o.target.notna()].copy()
    assert (
        mapped.donor_id.notna().all()
        and not mapped.donor_id.isin(["unknown", "na"]).any()
    )
    for threshold in [20, 10]:
        f = mapped[
            mapped.groupby(["donor_id", "target"]).target.transform("size") >= threshold
        ].copy()
        f = f[f.groupby("donor_id").target.transform("nunique") >= 5].copy()
        if f.donor_id.nunique() >= 7 and f.target.nunique() >= 6:
            break
    assert f.groupby("donor_id").study.nunique().max() == 1
    f["d"] = f.donor_id.map({x: i for i, x in enumerate(sorted(f.donor_id.unique()))})
    return f, dict(
        total=len(o),
        in_scope=int(eligible.sum()),
        class_mapped=len(mapped),
        cells=len(f),
        min_cells=threshold,
        donors=f.d.nunique(),
        classes=f.target.nunique(),
        subseries=f.groupby("study").d.nunique().to_dict(),
        donor_targets=f.groupby(["target", "d"]).ngroups,
        records_sha256=hashrecords(f.observation_joinid),
    )


def distance_rows(g):
    g = g.copy()
    g["gap_kb"] = (g.clearance / 1000).round().astype(int)
    g["gap_level"] = pd.qcut(g.gap_kb, 4, labels=False) + 1
    g["proximity"] = 1 / (1 + g.gap_kb / 1000.0)
    return g


def precision(f, pairs, raw, group, n, c):
    # External half-metacell pilot on training loci only, using a common count scale.
    rng = np.random.default_rng(107)
    ix = rng.choice(raw.shape[1], size=n, replace=False)
    h = []
    for k in range(21):
        q = raw[group == k][:, ix]
        h.append([q[::2].sum(axis=0) + 0.1, q[1::2].sum(axis=0) + 0.1])
    h = np.asarray(h)

    def norm(x):
        z = np.log2(1 + x * 1e6 / x.sum(axis=1, keepdims=True))
        z -= z.mean(axis=0)
        z -= z.mean(axis=1, keepdims=True)
        return z / np.linalg.norm(z, axis=1, keepdims=True)

    source = norm(h[:, 0])
    co = f.groupby(["d", "target"]).size()
    pilot = []
    lookup = {}
    for k, sub in pairs.groupby("ti"):
        lookup[k] = source[sub[sub.level == 1].si].mean(axis=0) - source[
            sub[sub.level == 5].si
        ].mean(axis=0)
    for k in range(12):
        for d, q in co.groupby(level=0):
            tid = [c.celltype.tolist().index(x) for x in q.index.get_level_values(1)]
            rate = h[tid, 1]
            pseudo = rng.poisson(
                rate
                / rate.sum(axis=1, keepdims=True)
                * np.minimum(q.values, 200)[:, None]
                * 100
            )
            pilot.append(
                np.mean(
                    np.sum(norm(pseudo) * np.stack([lookup[j] for j in tid]), axis=1)
                )
            )
    return np.std(pilot, ddof=1)


def manifest(p):
    g, tr, mm, c = construct()
    tag = "f6c5.json" if p == "A" else "2317.json"
    fname = p + ".h5ad"
    verify([tag, fname])
    md = json.loads((D / tag).read_text())
    v = md["dataset_versions"][0]
    asset = next(x for x in v["assets"] if x["filetype"] == "H5AD")
    assert (
        v["raw_data_location"] == "raw.X"
        and json.loads((P / "inputs.json").read_text())[fname]["url"] == asset["url"]
    )
    assert asset["filesize"] == (D / fname).stat().st_size
    with h5py.File(D / fname) as h:
        f, log = match(p, h)
        assert log["total"] == v["cell_count"]
        var = pd.DataFrame({"gene": varids(h["raw"])})
        var["feature"] = var.index
        assert var.gene.is_unique
        assert h["raw/X"].attrs["encoding-type"] == "csr_matrix"
    log.update(
        version=v["dataset_version_id"],
        doi=md["doi"],
        collection=md["collection_id"],
        dataset=v["dataset_id"],
        asset_sha256=sha(D / fname),
        release=v["published_at"],
    )
    # Reproducible input membership for every baseline/axis and actual cached row.
    e = g[g.strict].merge(var, how="inner", on="gene", validate="1:1")
    main = distance_rows(e[e.main])
    assert (
        set(e.gene).isdisjoint(tr.gene)
        and e.clearance.ge(1048576).all()
        and e.test.ge(0).all()
    )
    assert e.train.lt(0).all() and e.valid.lt(0).all()
    log.update(
        genes=len(main),
        blocks=main.block.nunique(),
        all_types=len(e),
        unmatched_strict=int(g.strict.sum() - len(e)),
        sources="21 observed reference names, train-core external expression only for proximity. Baselines fixed zero, log v46 length, off-target model mean for raw profiles.",
        condition_ids=c.condition.to_list(),
        evaluated_train_intersections=0,
        baseline_length_rows=len(main),
        baseline_mean_model_rows_per_target=len(main) * 20,
        reference_terms=len(tr) * len(mm),
    )
    f.to_csv(D / (p + "_eligible.csv"), index_label="i")
    members = (
        f.groupby(["d", "study", "target"])
        .observation_joinid.agg(n="size", ordered_hash=hashrecords)
        .reset_index()
    )
    members.to_csv(P / (p + "_groups.csv"), index=False)
    if p == "B":
        a = pd.read_csv(D / "A_eligible.csv")

        def hashes(x):
            return set(x.str.extract("([ACGT]{16})", expand=False).dropna())

        # An unqualified 10x barcode is reused across experiments. Count but do not equate to an observation.
        s, tb = hashes(a.cell), hashes(f.cell)
        old = pd.read_csv(P / "A_genes.csv")
        log["overlap"] = dict(
            joinid=len(set(a.observation_joinid) & set(f.observation_joinid)),
            full_index=len(set(a.cell) & set(f.cell)),
            unqualified_barcode=len(s & tb),
            donor_label_intersection=len(set(a.donor_id) & set(f.donor_id)),
            series_intersection=len(set(a.study) & set(f.study)),
            shared_eligible_genes=len(set(e.gene) & set(old.gene)),
            shared_conditions=len(set(a.target) & set(f.target)),
            shared_predictions="same model rows for same genes by design",
        )
        assert log["overlap"]["joinid"] == log["overlap"]["series_intersection"] == 0
    ids = ["gene", "row", "feature", "block", "main"]
    e[ids].merge(
        main[["gene", "gap_level", "proximity", "gap_kb"]], how="left", on="gene"
    ).to_csv(P / (p + "_genes.csv"), index=False)
    for k, d in main.groupby("gap_level"):
        log["distance_" + str(k)] = dict(
            n=len(d),
            blocks=d.block.nunique(),
            similarity=d.proximity.mean(),
            range_kb=[d.gap_kb.min(), d.gap_kb.max()],
            distinct=d.gap_kb.nunique(),
        )
    pairs, raw, group = reference(tr, mm, c)
    pairs = pairs[pairs.target.isin(f.target.unique())].copy()
    pairs["fine"] = np.ceil(pairs["rank"] / 2).astype(int)
    pairs.to_csv(P / (p + "_pairs.csv"), index=False)
    rows = members.merge(pairs, on="target")
    assert len(rows) == 20 * len(members)
    lvl = []
    for k, a in rows.groupby("level"):
        sub = pairs[pairs.level == k]
        distinct = sub.sim.round(4).nunique()
        avg = a.groupby(["d", "target"]).sim.mean().groupby("d").mean().mean()
        lvl.append(
            dict(
                level=k,
                donors=a.d.nunique(),
                targets=a.target.nunique(),
                sources=a.source.nunique(),
                donor_target_sources=len(a),
                pairs=len(sub),
                distinct=distinct,
                ties=len(sub) - distinct,
                min=sub.sim.min(),
                max=sub.sim.max(),
                q25=sub.sim.quantile(0.25),
                median=sub.sim.median(),
                q75=sub.sim.quantile(0.75),
                mean=avg,
            )
        )
    log["levels"] = lvl
    means = [a["mean"] for a in lvl]
    log["resolution"] = 0.0001
    log["effective"] = pairs.sim.round(4).nunique()
    log["pairs"] = len(pairs)
    log["by_target_distinct"] = (
        pairs.assign(v=pairs.sim.round(4)).groupby("target").v.nunique().to_dict()
    )
    pilot = precision(f, pairs, raw, group, len(main), c)
    sd = max(0.045, pilot)
    if p == "B":
        sd = max(sd, json.loads((R / "A_metrics.json").read_text())["paired_sd"])
    half = t.ppf(0.975, log["donors"] - 1) * sd / np.sqrt(log["donors"])
    log["plan"] = dict(pilot_sd=pilot, design_sd=sd, half=half, max_half=0.08)
    log["gate"] = bool(
        len(lvl) == 5
        and log["donors"] >= 7
        and log["classes"] >= 6
        and log["genes"] >= 800
        and log["blocks"] >= 90
        and all(a["sources"] >= 4 and a["donors"] == log["donors"] for a in lvl)
        and np.all(np.diff(means) < 0)
        and means[0] - means[-1] >= 0.045
        and half <= 0.08
        and pairs.groupby("target")["level"].nunique().min() == 5
    )
    dump(P / (p + "_gate.json"), log)
    print(
        p,
        {
            k: log[k]
            for k in [
                "gate",
                "genes",
                "blocks",
                "all_types",
                "donors",
                "classes",
                "cells",
                "donor_targets",
                "plan",
                "effective",
            ]
        },
        means,
        [a["sources"] for a in lvl],
        log.get("overlap"),
    )
    files = [
        P / (p + "_" + name)
        for name in ("groups.csv", "genes.csv", "pairs.csv", "gate.json")
    ] + [
        P / "split_audit.json",
        P / "reference_genes.csv.gz",
        P / "metacells.csv",
        Path("spec/discovery.md"),
        Path("spec/mapping.csv"),
    ]
    if p == "B":
        files += [Path("spec/replication.md")]
    return log, files


if __name__ == "__main__":
    p = sys.argv[1]
    log, files = manifest(p)
    if log["gate"]:
        evidence("before_" + p, files)
