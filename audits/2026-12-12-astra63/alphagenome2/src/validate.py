"""Audit receipts and independently replay the locked effects. Run without arguments for portable checks."""

import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import t
from sources import P, sha, verify, dump
from panel import R


def j(f):
    return json.loads(Path(f).read_text())


def public():
    receipts = {}
    for arm in ("A", "B", "609", "021"):
        for stage in ("before", "after"):
            x = j(P / ("receipt_" + stage + "_" + arm + ".json"))
            for k, v in x["sha256"].items():
                assert sha(k) == v, k
            receipts[stage + arm] = x["utc"]
    for a, b in [("A", "B"), ("609", "021")]:
        assert (
            receipts["before" + a]
            < receipts["after" + a]
            < receipts["before" + b]
            < receipts["after" + b]
        )
    out = {}
    for p in "AB":
        df = pd.read_csv(R / (p + "_scores.csv.gz"))
        q = pd.read_csv(P / (p + "_pairs.csv"))
        g = pd.read_csv(P / (p + "_groups.csv"))
        m = j(R / (p + "_metrics.json"))
        ix = ["d", "target", "source"]
        expected = g.merge(q, on="target")
        assert not df.duplicated(ix).any() and set(map(tuple, df[ix].values)) == set(
            map(tuple, expected[ix].values)
        )
        check = df.merge(expected, on=ix, validate="1:1")
        assert np.allclose(check.sim_x, check.sim_y) and np.array_equal(
            check.level_x, check.level_y
        )
        assert (check.target != check.source).all()
        sim = df.groupby(["d", "target", "level"]).sim.mean().unstack()
        assert np.all(np.diff(sim, axis=1) < 0)
        wide = (
            df.groupby(["d", "target", "level"])
            .r.mean()
            .unstack()
            .groupby(level="d")
            .mean()
        )
        gap = wide[1] - wide[5]
        half = t.ppf(0.975, len(gap) - 1) * gap.sem()
        assert np.allclose(
            [gap.mean(), half], [m["primary"]["mean"], m["primary"]["half"]]
        )
        assert np.allclose(
            wide.mean().to_numpy(),
            pd.read_csv(R / (p + "_curve.csv")).query(
                "grouping=='level' and metric=='r'"
            )["mean"],
        )
        assert m["primary"]["lo"] > 0.05 and half <= 0.08 and m["genomic"]["lo"] > 0
        assert all(m["criteria"].values())
        out[p] = dict(
            n=len(df),
            donors=len(gap),
            mean=gap.mean(),
            half=half,
            positive=int((gap > 0).sum()),
            sign_tail=2 ** (-len(gap)) if (gap > 0).all() else None,
        )
    for i in ("609", "021"):
        q = pd.read_csv(R / (i + "_scores.csv"))
        m = j(R / (i + "_metrics.json"))
        v = pd.read_csv(P / (i + "_panel.csv"))
        assert set(q.rid) <= set(v[v.matches == 1].rid)
        assert q.rid.is_unique and np.isclose(
            q.correct.mean(), m["overall"]["accuracy"]
        )
        d = pd.read_csv(R / (i + "_curve.csv"))
        for k, g in d.groupby("grouping"):
            assert np.allclose(q.groupby(k).correct.mean().to_numpy(), g.accuracy)
        out[i] = dict(
            n=len(q),
            correct=q.correct.sum(),
            matched=int(v.matches.eq(1).sum()),
            clusters=q.cluster.nunique(),
        )
    print("Recomputed from scored rows", out)
    return out


def tabix_audit(i):
    import remote_qtl as q, zlib

    s = q.archive().query("eligible")
    # Independently verify ordering and coverage of each requested position by the exact tabix chunk,
    # with complete BGZF blocks and the first virtual offset within or before the requested interval.
    idx = q.readindex(i)
    bounds = []
    blocks = 0
    for x, y, b in q.blocks(i):
        epochs = []
        assert b[:2] == b"\x1f\x8b"
        while b[:2] == b"\x1f\x8b":
            d = zlib.decompressobj(31)
            data = d.decompress(b)
            if not d.eof:
                break
            epochs.append(data)
            blocks += 1
            b = d.unused_data
        assert epochs
        bounds.append((x, y))
    ends = [y for x, y in bounds]
    for a in s.itertuples():
        k = (a.pos - 1) // 16384
        h = idx[str(int(a.chrom))]
        assert k < len(h)
        offset = int(h[k])
        j = np.searchsorted(ends, offset)
        assert j < len(bounds) and bounds[j][0] <= offset
        later = h[k + 1 :][h[k + 1 :] > offset]
        if len(later):
            assert int(later[0]) + 65535 <= bounds[j][1]
    r = q.rows(i)
    ass = s.variant.isin(r.variant)
    g = s.merge(
        r.groupby(["gene", "variant"]).size().rename("m"),
        on=["gene", "variant"],
        how="left",
    )
    return dict(
        complete_bgzf_blocks=blocks,
        ranges=len(bounds),
        indexed_snvs=len(s),
        allele_in_table=int(ass.sum()),
        allele_absent=int((~ass).sum()),
        allele_without_gene=int(ass.sum() - g.m.notna().sum()),
        unambiguous=int(g.m.eq(1).sum()),
    )


def full():
    from linkage import link, split
    from panel import manifest, evidence
    from variants import qualified

    verify()
    details = {}
    for p in "AB":
        log, files = manifest(p)
        assert log["gate"]
        evidence("before_" + p, files)
        # Check source columns against reconstructed intervals, with no reliance on stored flags.
        g = pd.read_csv(P / (p + "_genes.csv"))
        bed = split()
        intervals = bed[bed.role.eq("train")]
        ix = pd.read_csv(P / "reference_genes.csv.gz")
        assert ix.gene.is_unique and set(ix.gene).isdisjoint(g.gene)
        r = bed.loc[ix.train]
        assert r.role.eq("train").all()
        assert (
            (r.chrom.to_numpy() == ix.chrom).all()
            and (r.s.to_numpy() <= ix.start).all()
            and (r.e.to_numpy() >= ix.end).all()
        )
        link32, _ = link()
        t = pd.read_csv(P / "cache_map.csv.gz").set_index("row").loc[g.row]
        assert (t.gene.to_numpy() == g.gene).all() and (
            link32.loc[g.row, "gene"].to_numpy() == g.gene
        ).all()
        r = bed.loc[t.test]
        assert r.role.eq("test").all() and (r.chrom.to_numpy() == t.chrom).all()
        assert (r.s.to_numpy() <= t.start).all() and (r.e.to_numpy() >= t.end).all()
        # Complete all-position check of nearest window distances and v32 body overlap bounds.
        clearance = []
        for u in t.itertuples():
            mids = intervals[intervals.chrom == u.chrom].mid.to_numpy()
            assert len(mids) > 0
            c = (np.maximum(u.start - mids, mids - u.end) - 525312).min()
            assert c == u.clearance and c >= 1048576
            a = link32.iloc[u.Index]
            gap = (np.maximum(a.start - mids, mids - a.end) - 525312).min()
            assert gap > 0 and a.end - a.start <= 1048576
            clearance.append(gap)
        details[p] = dict(
            test=len(g),
            verified_reference_genes=len(ix),
            train_violations=0,
            v32_min_clearance=int(min(clearance)),
        )
    for i in ["609", "021"]:
        m, files = qualified(i)
        evidence("before_" + i, files)
        details[i] = tabix_audit(i)
        assert details[i]["unambiguous"] == m["matched"]
    return details


if __name__ == "__main__":
    if "full" in sys.argv:
        result = full()
        dump(P / "closure_checks.json", dict(inputs=result, portable=public()))
    else:
        public()
