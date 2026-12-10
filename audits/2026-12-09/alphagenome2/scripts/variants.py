"""Join a complete released natural-SNV cohort to independent, ALT-oriented cis-eQTL associations."""

from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import io
import json
import struct
import time
import zlib
import numpy as np
import pandas as pd
import requests
from scipy.stats import t
from common import CACHE, E, R, get, sha, dump
from panel import annotation

URL = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000231/QTD000231.all.tsv.gz"
TEST = ["chr3", "chr6", "chr9", "chr12", "chr16", "chr18", "chr19", "chr21"]
BANDS = ["0–5 kb", ">5–25 kb", ">25–100 kb", ">100 kb"]


def index_intervals(index, positions):
    data = io.BytesIO(gzip.decompress(index))

    def unpack(fmt):
        return struct.unpack(fmt, data.read(struct.calcsize(fmt)))

    assert data.read(4) == b"TBI\x01"
    n, fmt, seq, beg, end, meta, skip, l_nm = unpack("<8i")
    names = data.read(l_nm).rstrip(b"\0").decode().split("\0")
    assert (seq, beg, end) == (2, 3, 3)
    chunks = []
    for cc in names:
        bins = {}
        for j in range(unpack("<i")[0]):
            k, num = unpack("<Ii")
            bins[k] = [unpack("<QQ") for i in range(num)]
        nint = unpack("<i")[0]
        linear = unpack("<" + "Q" * nint)
        for pos in positions.get(cc, []):
            x = pos - 1
            lower = linear[x >> 14] if (x >> 14) < len(linear) else 0
            for k in [
                0,
                1 + (x >> 26),
                9 + (x >> 23),
                73 + (x >> 20),
                585 + (x >> 17),
                4681 + (x >> 14),
            ]:
                for a, b in bins.get(k, []):
                    if b > lower:
                        chunks.append((max(a, lower) >> 16, (b >> 16) + 65535))
    merged = []
    for a, b in sorted(set(chunks)):
        if merged and a <= merged[-1][1] + 32768:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    return merged


def bytes_range(ran):
    a, b = ran
    cache = CACHE / "eqtl_ranges"
    cache.mkdir(exist_ok=True)
    path = cache / f"{a}_{b}.bgz"
    if path.exists():
        return path
    for trial in range(4):
        try:
            res = requests.get(
                URL, headers={"Range": f"bytes={a}-{b}"}, timeout=(10, 60)
            )
            res.raise_for_status()
            if res.status_code != 206 or not res.headers.get(
                "content-range", ""
            ).startswith(f"bytes {a}-"):
                raise ValueError("Unexpected range")
            path.write_bytes(res.content)
            return path
        except (requests.RequestException, ValueError):
            if trial == 3:
                raise
            time.sleep(2**trial)


def complete_lines(path):
    raw = path.read_bytes()
    off = 0
    parts = []
    while off + 18 <= len(raw) and raw[off : off + 2] == b"\x1f\x8b":
        length = struct.unpack_from("<H", raw, off + 16)[0] + 1
        if off + length > len(raw):
            break
        parts.append(zlib.decompress(raw[off : off + length], 31))
        off += length
    lines = b"".join(parts).split(b"\n")
    # A first partial line is rejected by field-count validation in the caller.
    return lines[:-1]


def candidate():
    src = get("variants.parquet")
    keys = [
        "variant_id",
        "gene_id",
        "biosample_name",
        "biosample_curie",
        "track_name",
        "output_type",
        "imputation_mode",
        "is_positive_control",
        "variant_scorer",
        "cellxgene_dataset_id",
        "paper_doi",
    ]
    d = pd.read_parquet(src, columns=keys)
    keep = (
        d.output_type.eq("SC_GENE_EXPRESSION")
        & d.imputation_mode.eq("observed")
        & d.biosample_name.str.startswith("colon ")
        & (~d.is_positive_control)
    )
    q = d[keep].copy()
    assert len(q) > 0 and q.variant_scorer.nunique() == 1
    inputs = q[
        [
            "biosample_curie",
            "biosample_name",
            "track_name",
            "cellxgene_dataset_id",
            "paper_doi",
        ]
    ].drop_duplicates()
    inputs.to_csv(E / "variant_reference_tracks.tsv", sep="\t", index=False)
    rows = q[["variant_id", "gene_id"]].drop_duplicates().copy()
    rows[["chrom", "pos", "ref", "alt"]] = rows.variant_id.str.extract(
        r"^(chr[0-9XY]+):(\d+):([ACGT])>([ACGT])$"
    ).values
    valid = rows.dropna(subset=["chrom", "pos"]).copy()
    valid["pos"] = valid.pos.astype(int)
    g = annotation()[["tss", "chrom"]].rename(columns={"chrom": "gene_chr"})
    valid = valid.join(g, on="gene_id")
    valid["key_ok"] = valid.chrom.eq(valid.gene_chr)
    valid["distance"] = (valid.pos - 1 - valid.tss).abs()
    valid["band"] = np.searchsorted([5000, 25000, 100000], valid.distance, side="left")
    valid["block"] = valid.chrom + "_" + ((valid.pos - 1) // 1000000).astype(str)
    valid["test_chr"] = valid.chrom.isin(TEST)
    dump(
        E / "variant_sources.json",
        dict(
            score_sha256=sha(src),
            scope="All reference-condition colon SC_GENE_EXPRESSION rows with observed track metadata, excluding the upstream author positive controls",
            all_release_rows=len(d),
            all_eligible_track_rows=len(q),
            all_unique_variant_gene_keys=len(rows),
            non_snvs=int(len(rows) - len(valid)),
            unknown_gene_or_wrong_chromosome=int((~valid.key_ok).sum()),
            checkpoint="v2 API client create(key, timeout=30) uses the documented all-folds default. No imputation split, no newly scored variants, weight hash unavailable.",
            call_hash=sha(get("variant_call.py")),
            client_hash=sha(get("client_v2.py")),
            source_study="IBD GWAS credible-set ascertainment of natural SNVs. Marker and target ranking outside the audit.",
            test_chromosomes=TEST,
            reference_tracks=len(inputs),
            baseline="always ALT-up; no response-label sources",
            axis="GRCh38 GENCODE v46 strand-aware outer gene 5-prime boundary, zero-based TSS vs POS−1; positional proxy, not training-locus holdout",
        ),
    )
    return valid, keep


def retrieve():
    rows, _ = candidate()
    positions = rows.groupby(rows.chrom.str[3:]).pos.unique().to_dict()
    idx = get("qtl.tbi")
    seg = index_intervals(idx.read_bytes(), positions)
    dump(
        E / "variant_ranges.json",
        dict(
            index_sha256=sha(idx),
            source=URL,
            ranges=seg,
            bytes_requested=sum(b - a + 1 for a, b in seg),
            dataset="GTEx v10 transverse colon, QTD000231",
            decision="Read the complete range union once. Retain all exact panel matches with no effect or p-value threshold.",
        ),
    )
    if sum(b - a + 1 for a, b in seg) > 1_000_000_000:
        raise RuntimeError("Use chromosome parquet fallback for range union >1 GB")
    with ThreadPoolExecutor(4) as pool:
        paths = list(pool.map(bytes_range, seg))
    allowed = set(
        zip(rows.chrom.str[3:], rows.pos.astype(str), rows.ref, rows.alt, rows.gene_id)
    )
    result = {}
    for path in paths:
        for line in complete_lines(path):
            c = line.split(b"\t")
            if len(c) != 19:
                continue
            k = tuple(x.decode() for x in [c[1], c[2], c[3], c[4], c[16]])
            if k in allowed:
                value = tuple(s.decode() for s in [c[0], c[9], c[10], c[8]])
                if k in result and result[k] != value:
                    raise ValueError("Conflicting nominal variant–gene record")
                result[k] = value
    m = pd.DataFrame(
        [(*k, *v) for k, v in sorted(result.items())],
        columns=[
            "chrom",
            "pos",
            "ref",
            "alt",
            "gene_id",
            "trait_id",
            "beta",
            "se",
            "pvalue",
        ],
    )
    m.to_csv(
        CACHE / "variant_measured.tsv.gz",
        sep="\t",
        index=False,
        compression={"method": "gzip", "mtime": 0},
    )
    dump(
        E / "variant_range_checks.json",
        dict(
            matched_keys=len(m),
            segments=[
                {
                    "first": ab[0],
                    "last": ab[1],
                    "bytes": p.stat().st_size,
                    "sha256": sha(p),
                }
                for ab, p in zip(seg, paths)
            ],
        ),
    )


def prep():
    p, _ = candidate()
    m = pd.read_csv(
        CACHE / "variant_measured.tsv.gz",
        sep="\t",
        usecols=["chrom", "pos", "ref", "alt", "gene_id"],
        dtype={"chrom": str},
    )
    m.chrom = "chr" + m.chrom
    p = p.merge(
        m.assign(measured=True),
        on=["chrom", "pos", "ref", "alt", "gene_id"],
        how="left",
        validate="1:1",
    )
    p["measured"] = p.measured.eq(True)
    p = p.sort_values(["chrom", "pos", "gene_id"]).reset_index(drop=True)
    p.to_csv(
        E / "variant_panel.tsv.gz",
        sep="\t",
        index=False,
        compression={"method": "gzip", "mtime": 0},
    )
    z = p[p.measured & p.key_ok & p.test_chr]
    cover = (
        z.groupby("band")
        .agg(
            rows=("pos", "size"),
            snvs=("variant_id", "nunique"),
            blocks=("block", "nunique"),
            min_bp=("distance", "min"),
            max_bp=("distance", "max"),
        )
        .reindex(range(4), fill_value=0)
    )
    passed = (
        len(cover) == 4
        and cover.blocks.min() >= 25
        and min(cover.snvs.iloc[[0, 3]]) >= 100
    )
    dump(
        E / "variant_gate.json",
        dict(
            cache_keys=len(p),
            measured_exact_keys=int(p.measured.sum()),
            unmatched_keys=int((~p.measured).sum()),
            chrom_verified_keys=int(p.key_ok.sum()),
            test_matched=int(len(z)),
            levels=cover.to_dict("index"),
            passed=bool(passed),
            selection="metadata only; no beta, p value or score enters level construction",
            split="Full-genome baseline and model; eight benchmark chromosomes held out from benchmark tuning only",
            CEDAR="Reserved, reference QTD000068, 286 transverse colon donors. Open only if the development gates and frozen scientific test pass.",
        ),
    )


def score():
    gate = json.loads((E / "variant_gate.json").read_text())
    p = pd.read_csv(E / "variant_panel.tsv.gz", sep="\t")
    p = p[p.key_ok & p.measured]
    d = pd.read_parquet(
        get("variants.parquet"),
        columns=[
            "variant_id",
            "gene_id",
            "biosample_curie",
            "biosample_name",
            "output_type",
            "imputation_mode",
            "is_positive_control",
            "raw_score",
            "track_strand",
            "gene_strand",
        ],
    )
    d = d[
        d.output_type.eq("SC_GENE_EXPRESSION")
        & d.imputation_mode.eq("observed")
        & d.biosample_name.str.startswith("colon ")
        & ~d.is_positive_control
    ]
    # Upstream tidy_scores uses gene-strand-aware scoring. Verify the saved strands.
    d = d[d.track_strand.eq(d.gene_strand) | d.track_strand.eq(".")]
    v = (
        d.groupby(["variant_id", "gene_id", "biosample_curie"])
        .raw_score.mean()
        .groupby(level=[0, 1])
        .mean()
        .rename("prediction")
    )
    m = pd.read_csv(CACHE / "variant_measured.tsv.gz", sep="\t", dtype={"chrom": str})
    m.chrom = "chr" + m.chrom
    p = p.merge(m, on=["chrom", "pos", "ref", "alt", "gene_id"], validate="1:1").join(
        v, on=["variant_id", "gene_id"]
    )
    missing = int(p.prediction.isna().sum())
    zero = int((p.beta == 0).sum())
    p = p.dropna(subset=["prediction", "beta"])
    p = p[p.beta.ne(0)].copy()
    p["correct"] = np.where(
        p.prediction == 0, 0.5, (np.sign(p.prediction) == np.sign(p.beta)).astype(float)
    )
    p["baseline"] = p.beta.gt(0).astype(float)
    p["block5"] = p.chrom + "_" + ((p.pos - 1) // 5000000).astype(str)
    p.to_csv(CACHE / "variant_scored.tsv.gz", sep="\t", index=False)
    out = []
    con = []
    suff = []
    overall = []
    evidence = p[["block", "block5", "test_chr", "band", "correct", "baseline"]].copy()
    evidence.insert(
        0,
        "unit",
        [
            (hashlib.sha256((v + "|" + g).encode()).hexdigest()[:20])
            for v, g in zip(p.variant_id, p.gene_id)
        ],
    )
    assert evidence.unit.is_unique
    evidence.sort_values("unit").to_csv(
        R / "variant_pair_scores.tsv.gz",
        sep="\t",
        index=False,
        compression={"method": "gzip", "mtime": 0},
    )
    for scope, q in [
        ("benchmark chromosomes", p[p.test_chr]),
        ("all released chromosomes", p),
    ]:
        for key in ["correct", "baseline"]:
            by = q.groupby("block")[key].agg(["sum", "count"])
            n = len(by)
            loo = (q[key].sum() - by["sum"]) / (len(q) - by["count"])
            hw = t.ppf(0.975, n - 1) * np.sqrt(
                (n - 1) / n * ((loo - loo.mean()) ** 2).sum()
            )
            overall.append(
                dict(
                    scope=scope,
                    method=key,
                    rows=len(q),
                    snvs=q.variant_id.nunique(),
                    genes=q.gene_id.nunique(),
                    blocks=n,
                    estimate=q[key].mean(),
                    lower=q[key].mean() - hw,
                    upper=q[key].mean() + hw,
                )
            )
        for band, g in q.groupby("band"):
            for k, h in g.groupby("block"):
                suff.append(
                    [
                        scope,
                        band,
                        k,
                        len(h),
                        h.correct.sum(),
                        h.baseline.sum(),
                        (h.prediction == 0).sum(),
                    ]
                )
            outrow = dict(
                scope=scope,
                band=int(band),
                range=BANDS[band],
                rows=len(g),
                snvs=g.variant_id.nunique(),
                genes=g.gene_id.nunique(),
                blocks=g.block.nunique(),
                chromosomes=g.chrom.nunique(),
                median_bp=float(g.distance.median()),
                accuracy=float(g.correct.mean()),
                baseline=float(g.baseline.mean()),
                tie_fraction=float(g.prediction.eq(0).mean()),
            )
            for key in ["correct", "baseline"]:
                v = g.groupby("block")[key].agg(["sum", "count"])
                avg = (v["sum"].sum() - v["sum"]) / (v["count"].sum() - v["count"])
                n = len(v)
                hw = (
                    float(
                        t.ppf(0.975, n - 1)
                        * np.sqrt((n - 1) / n * np.sum((avg - avg.mean()) ** 2))
                    )
                    if n > 1
                    else np.nan
                )
                outrow[key + "_lo"] = g[key].mean() - hw
                outrow[key + "_hi"] = g[key].mean() + hw
            out.append(outrow)

        def drop(z):
            a = z[z.band == 0].correct
            b = z[z.band == 3].correct
            return a.mean() - b.mean()

        for unit in ["block", "block5", "chrom"]:
            ids = q[unit].unique()
            ds = np.array([drop(q[q[unit] != k]) for k in ids])
            n = len(ds)
            hw = t.ppf(0.975, n - 1) * np.sqrt(
                (n - 1) / n * ((ds - ds.mean()) ** 2).sum()
            )
            con.append(
                dict(
                    scope=scope,
                    unit=unit,
                    clusters=n,
                    difference=drop(q),
                    lower=drop(q) - hw,
                    upper=drop(q) + hw,
                )
            )
    pd.DataFrame(out).to_csv(R / "variant_curve.tsv", sep="\t", index=False)
    pd.DataFrame(overall).to_csv(R / "variant_overall.tsv", sep="\t", index=False)
    pd.DataFrame(con).to_csv(R / "variant_contrasts.tsv", sep="\t", index=False)
    pd.DataFrame(
        suff,
        columns=["scope", "band", "block", "pairs", "correct_credit", "alt_up", "ties"],
    ).to_csv(R / "variant_cluster_totals.tsv", sep="\t", index=False)
    dump(
        R / "variant_summary.json",
        dict(
            role="exploratory" if not gate["passed"] else "development",
            retained=len(p),
            genes=p.gene_id.nunique(),
            snvs=p.variant_id.nunique(),
            missing_scores=missing,
            zero_measured_beta=zero,
            independent_B_opened=False,
            genome_wide_claim=False,
            unique_loci_1Mb=p.block.nunique(),
            upstream_noncommercial_scores_rebuild="scripts/variants.py score regenerates local scored rows from archive and measured public data",
        ),
    )


if __name__ == "__main__":
    import sys

    {"retrieve": retrieve, "gate": prep, "score": score}[sys.argv[1]]()
