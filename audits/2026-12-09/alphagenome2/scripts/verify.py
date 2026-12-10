"""Validate the compact results and optionally trace every source and row key again."""

from __future__ import annotations
import argparse
from collections import defaultdict
import hashlib
import json
import re
import zipfile
import numpy as np
import pandas as pd
from scipy.stats import t
from common import CACHE, E, R, get, sha, dump


def expression_replay(panel):
    pairs = pd.read_csv(R / f"expression_{panel}_pair_scores.tsv.gz", sep="\t")
    averages = (
        pairs.groupby(["target", "source", "band"])[["spearman", "baseline"]]
        .mean()
        .reset_index()
    )
    bands = (
        averages.groupby(["target", "band"])[["spearman", "baseline"]]
        .mean()
        .groupby("band")
        .mean()
    )
    orig = pd.read_csv(R / f"expression_{panel}_curve.tsv", sep="\t").set_index("band")
    np.testing.assert_allclose(
        bands, orig[["spearman", "baseline"]], rtol=0, atol=2e-14
    )
    d = pd.read_csv(R / f"expression_{panel}_deletions.tsv", sep="\t")
    delta = bands.spearman.loc[0] - bands.spearman.loc[3]
    variance = 0.0
    df = 100000
    for key in ["block"] + (["donor"] if panel == "B" else []):
        x = d[d.unit == key]
        v = (x.band0 - x.band3).to_numpy()
        variance += (len(v) - 1) * np.var(v)
        df = min(df, len(v) - 1)
    hw = t.ppf(0.975, df) * np.sqrt(variance)
    j = json.loads((R / f"expression_{panel}.json").read_text())
    np.testing.assert_allclose(
        [delta, delta - hw, delta + hw],
        [j["contrast"], j["lower"], j["upper"]],
        atol=2e-14,
    )
    # Same-target and same-source adjustment removes generic reference quality as an explanation.
    a = averages[averages.band.isin([0, 3])].copy()
    w = 1 / a.groupby(["target", "band"]).source.transform("count").to_numpy()
    X = np.column_stack(
        [
            np.ones(len(a)),
            a.band.eq(0),
            pd.get_dummies(a.target, drop_first=True),
            pd.get_dummies(a.source, drop_first=True),
        ]
    ).astype(float)
    coef = np.linalg.lstsq(
        X * np.sqrt(w)[:, None], a.spearman * np.sqrt(w), rcond=None
    )[0][1]
    target_contrasts = averages.groupby(["target", "band"]).spearman.mean().unstack()
    drops = target_contrasts[0] - target_contrasts[3]
    return dict(
        panel=panel,
        primary=float(delta),
        lower=float(delta - hw),
        upper=float(delta + hw),
        source_and_target_FE=float(coef),
        positive_target_contrasts=int((drops > 0).sum()),
        targets=len(drops),
        smallest_leave_one_target_out=float(
            (drops.sum() - drops.max()) / (len(drops) - 1)
        ),
    )


def variant_replay():
    rows = pd.read_csv(R / "variant_pair_scores.tsv.gz", sep="\t")
    assert rows.unit.is_unique
    levels = pd.read_csv(R / "variant_curve.tsv", sep="\t")
    overall = pd.read_csv(R / "variant_overall.tsv", sep="\t")
    for name, group in [
        ("benchmark chromosomes", rows[rows.test_chr]),
        ("all released chromosomes", rows),
    ]:
        for i in range(4):
            p = group[group.band == i]
            r = levels[(levels.scope == name) & (levels.band == i)].iloc[0]
            np.testing.assert_allclose(
                [len(p), p.correct.mean(), p.baseline.mean()],
                [r.rows, r.accuracy, r.baseline],
                atol=1e-12,
            )
        for key in ["correct", "baseline"]:
            g = group.groupby("block")[key].agg(["sum", "count"])
            theta = group[key].mean()
            n = len(g)
            omit = (group[key].sum() - g["sum"]) / (len(group) - g["count"])
            h = t.ppf(0.975, n - 1) * np.sqrt((n - 1) * np.var(omit, ddof=0))
            r = overall[(overall.scope == name) & (overall.method == key)].iloc[0]
            np.testing.assert_allclose(
                [theta, theta - h, theta + h],
                [r.estimate, r.lower, r.upper],
                atol=1e-12,
            )
    return dict(
        scored_units=len(rows),
        benchmark_units=int(rows.test_chr.sum()),
        replay="all overall estimates, intervals, per-band denominators and accuracies agree",
    )


def source_checks():
    from panel import annotation, blood, gate_genes, gate_pairs

    g0 = pd.read_csv(E / "expression_gene_panel.tsv.gz", sep="\t")
    g, l = gate_genes(pd.read_csv(CACHE / "b_features.tsv", sep="\t").gene_id)
    for name in [
        "eligible",
        "exclusion",
        "gene_id",
        "template_index",
        "cache_row",
        "central_fold",
        "training_window_overlap",
    ]:
        pd.testing.assert_series_equal(
            g[name].reset_index(drop=True),
            g0[name],
            check_names=False,
            check_dtype=False,
        )
    g = g[g.eligible]
    p = gate_pairs()
    saved = pd.read_csv(E / "expression_pairs.tsv", sep="\t")
    pd.testing.assert_frame_equal(p.reset_index(drop=True), saved, check_dtype=False)
    assert (p.groupby(["panel", "target"]).eligible.nunique() == 1).all()
    # Independently verify the actual retained gene bodies against the interval coordinates.
    bed = pd.read_csv(
        get("ag_regions.bed.gz"),
        sep="\t",
        header=None,
        names=["chrom", "lo", "hi", "fold"],
    )
    ann = annotation()
    base = blood()
    errors = defaultdict(int)
    for x in g.itertuples():
        row = ann.loc[x.gene_id]
        c = bed[bed.chrom == row.chrom]
        # Query all neighboring centers within 1 Mb of the gene body.
        mid = (c.lo + c.hi) // 2
        errors["training_window_overlaps"] += int(
            (
                (mid - 524288 < row.end)
                & (mid + 524288 > row.start)
                & ~c.fold.isin(["fold3", "fold4"])
            ).any()
        )
        errors["wrong_central_fold"] += int(
            not (
                (c.lo <= row.tss)
                & (c.hi > row.tss)
                & c.fold.eq("fold3" if x.panel == "A" else "fold4")
            ).any()
        )
        errors["unmatched_external_baseline"] += int(
            not np.isclose(x.gtex_blood_tpm, base.loc[x.gene_id], rtol=0, atol=1e-12)
        )
    aa = g[g.panel == "A"]
    bb = g[g.panel == "B"]
    for x in bb.itertuples():
        a = aa[aa.chrom == x.chrom]
        errors["cross_panel_1Mb_overlap"] += int(
            ((a.start < x.end + 1000000) & (a.end > x.start - 1000000)).any()
        )
    assert not any(errors.values())
    # Pin the actual client version used by the cache producer, including the release wheel.
    wh = get("client2.whl")
    assert sha(wh) == "b76e97d69a806f19400e1d404345b180994e5c4d0ab9690c03380805fd65ee4d"
    with zipfile.ZipFile(wh) as z:
        mod = z.read("alphagenome/models/v2/dna_client.py").decode()
        loader = z.read("alphagenome/data/fold_intervals.py")
    assert (
        "FOLD_1" in mod
        and "ALL_FOLDS" in mod
        and loader == get("client_folds.py").read_bytes()
    )
    assert (
        'm = C.client("FOLD_1")' in get("conditions_upstream.py").read_text()
        and "m.supported_conditions(" in get("conditions_upstream.py").read_text()
    )
    for panel in ["A", "B"]:
        tg = set(p[p.panel.eq(panel) & p.eligible].source)
        assert tg == set(
            pd.read_csv(get("reference_conditions.tsv"), sep="\t").condition
        )
    # Rejoin every measured and predicted variant example from the original tables, independently.
    q = pd.read_parquet(
        get("variants.parquet"),
        columns=[
            "variant_id",
            "gene_id",
            "output_type",
            "biosample_name",
            "biosample_curie",
            "imputation_mode",
            "is_positive_control",
            "track_strand",
            "gene_strand",
            "raw_score",
        ],
    )
    q = q[
        q.output_type.eq("SC_GENE_EXPRESSION")
        & q.biosample_name.str.startswith("colon ")
        & q.imputation_mode.eq("observed")
        & ~q.is_positive_control
        & (q.track_strand.eq(q.gene_strand) | q.track_strand.eq("."))
    ]
    pred = (
        q.groupby(["variant_id", "gene_id", "biosample_curie"])
        .raw_score.mean()
        .groupby(level=[0, 1])
        .mean()
    )
    m = pd.read_csv(CACHE / "variant_measured.tsv.gz", sep="\t", dtype={"chrom": str})
    m["variant_id"] = (
        "chr" + m.chrom + ":" + m.pos.astype(str) + ":" + m.ref + ">" + m.alt
    )
    m = m.set_index(["variant_id", "gene_id"])
    m["prediction"] = pred
    assert not m.prediction.isna().any()
    score = pd.read_csv(R / "variant_pair_scores.tsv.gz", sep="\t").set_index("unit")
    for (vid, gid), v in m.iterrows():
        uid = hashlib.sha256((vid + "|" + gid).encode()).hexdigest()[:20]
        row = score.loc[uid]
        assert row.correct == (
            0.5
            if v.prediction == 0
            else float(np.sign(v.prediction) == np.sign(v.beta))
        ) and row.baseline == (v.beta > 0)
    assert len(score) == len(m)
    # Inspect independent collection lineages and sample records rather than comparing accession strings alone.
    a_geo = get("GSE194122.txt").read_text()
    b_geo = get("GSE308956.txt").read_text()
    asamp = get("bmmc_samples.txt").read_text()
    bsamp = get("femur_samples.txt").read_text()
    assert "12 healthy human donors" in a_geo and "AllCells (California)" in asamp
    assert (
        "elective total hip replacement" in b_geo
        and "University Health Network" in b_geo
    )
    aset = set(re.findall(r"!Sample_geo_accession = (GSM\d+)", asamp))
    bset = set(re.findall(r"!Sample_geo_accession = (GSM\d+)", bsamp))
    assert aset and bset and not aset & bset
    report = dict(
        recomputed_gene_rows=int(len(g0)),
        eligible_rows=len(g),
        source_windows_and_baseline=dict(errors),
        reconstructed_row_keys=l,
        observed_reference_conditions=21,
        eligible_target_reference_lookups=int(p.eligible.sum()),
        eligible_alt_effect_rows_checked=len(m),
        shared_eligible_gene_ids=len(set(aa.gene_id) & set(bb.gene_id)),
        geographic_lineage="NeurIPS data use independently procured AllCells donor marrow. GSE308956 is a prospective Canadian hip-replacement collection. The two use different assays and collection protocols.",
        public_sample_records=[len(aset), len(bset)],
        shared_GSM_accessions=len(aset & bset),
        identity_limits="Independent biological collections plus disjoint genomic panels; no access to personal identities. A is measured in a reference study used on training regions. The named model release has no public weight checksum.",
        client_release="2.0.0 wheel",
        client_wheel_sha256=sha(wh),
        command="python scripts/verify.py --sources",
    )
    dump(E / "source_recheck.json", report)
    return report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", action="store_true")
    args = ap.parse_args()
    d = dict(expression=[expression_replay(p) for p in "AB"], variants=variant_replay())
    dump(R / "independent_recalculation.json", d)
    if args.sources:
        source_checks()
    print(json.dumps(d, indent=2))


if __name__ == "__main__":
    main()
