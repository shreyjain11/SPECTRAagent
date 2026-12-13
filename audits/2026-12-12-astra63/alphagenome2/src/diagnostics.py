"""Additional post-replication diagnostics. These do not change the decision rule."""

import numpy as np, pandas as pd, h5py
from scipy.stats import rankdata
from linkage import construct, load, split, link, annotate, getcat, varids
from panel import R, hashrecords
from sources import D, P, dump
from score import unit, deviations, ci, contrast, donor_table, logcpm


def main():
    g, tr, mm, c = construct()
    cache = load("s2f/fold4/cache/scores_rna.pkl")
    key, _ = link()
    strict = int((annotate(key, split()).clearance >= -1024).sum())
    assert strict == cache["n4"][1]
    audit = {
        "strict_replay": [strict, len(key)],
        "role": "Extra external lookup at test genes only for comparator, no effect on levels. External atlas independent of A and B.",
        "metacells": len(mm),
        "metacell_ids_sha256": hashrecords(mm.mc),
    }
    with h5py.File(D / "mc.h5ad") as h:
        assert np.array_equal(getcat(h, "obs/_index")[mm.index], mm.mc)
        var = pd.DataFrame({"gene": varids(h)})
        var["ref_col"] = var.index
        raw = h["X"][:][mm.index].astype(float)
    # Preserve local input membership, verify every aggregate assignment.
    source = np.stack([raw[mm.ct.eq(ct).to_numpy()].sum(axis=0) for ct in c.celltype])
    allg = [pd.read_csv(P / (q + "_genes.csv")).query("main") for q in "AB"]
    common = set(allg[0].gene) & set(allg[1].gene)
    for p in "AB":
        mat = pd.read_csv(P / (p + "_genes.csv"))
        mat["a"] = mat.index
        eligible = mat[mat.main]
        j = eligible.merge(var, on="gene", validate="1:1")
        assert (
            j.gene.is_unique
            and set(j.gene).isdisjoint(tr.gene)
            and set(j.gene).issubset(g[g.main].gene)
        )
        assert j.gene.tolist() == var.iloc[j.ref_col].gene.tolist()
        j[["row", "ref_col", "gene"]].to_csv(P / (p + "_lookup_keys.csv"), index=False)
        audit[p] = {
            "mapped": len(j),
            "absent": len(eligible) - len(j),
            "lookup_entries": len(mm) * len(j),
            "axis_intersection": 0,
            "overlap_AB_primary": len(common),
        }
        Y = np.load(D / (p + "_aggregate.npz"))["Y"]
        model = np.exp2(cache["r4"]["ref-FOLD_1"]["lp"].T.astype(float)) - 1
        df = pd.read_csv(R / (p + "_scores.csv.gz"))
        groups = pd.read_csv(R / (p + "_matched.csv"))
        assert np.array_equal(groups.k, np.arange(len(groups)))
        d = groups.d.to_numpy()
        results = {}
        curves = []

        def record(n, z):
            curves.extend(
                dict(arm=n, level=k, **ci(t)) for k, t in donor_table(z).items()
            )
            results[n] = dict(**ci(contrast(z)), donors=z.d.nunique())

        def test(n, genes, X):
            z = df.copy()
            u = unit(deviations(logcpm(Y[:, genes.a]), d))
            f = unit(deviations(logcpm(X)))
            z["r"] = (u @ f.T)[z.k, z.si]
            record(n, z)
            return z

        test("external", j, source[:, j.ref_col])
        same = test("same_intersection", j, model[:, j.row])
        ab = eligible[eligible.gene.isin(common)]
        test("AB_common", ab, model[:, ab.row])
        record("original", df)
        results["external_vs_model_difference"] = ci(
            contrast(same) - contrast(test("external_recheck", j, source[:, j.ref_col]))
        )
        for name, keep in [
            (
                "without_erythroid",
                ~df.source.isin(["Erythroblast", "Normoblast", "Proerythroblast"]),
            ),
            ("matched_menu", df.source.isin(groups.target.unique())),
        ]:
            t = df[keep].copy()
            # Repeat the endpoint comparison with quartiles (use level code 5 for the far quarter).
            ranks = t.groupby("k")["sim"].transform(lambda s: rankdata(-s.round(4)))
            t["level"] = (
                np.ceil(4 * ranks / t.groupby("k").si.transform("size"))
                .replace({4: 5})
                .astype(int)
            )
            results[name] = dict(
                **ci(contrast(t)), donors=t.d.nunique(), sources=t.si.nunique()
            )
        ten = df[df.groupby("d").target.transform("nunique") == 10]
        if ten.d.nunique() > 1:
            record("all_ten", ten)
        # Projection subtracts all donor-by-target and source intercepts, including frequency effects.
        A = pd.get_dummies(df[["si", "k"]].astype(str), dtype=float).to_numpy()
        z = df.copy()
        r = z[["r", "sim"]].to_numpy()
        resid = r - A @ np.linalg.lstsq(A, r, rcond=None)[0]
        z[["r", "sim"]] = resid
        record("residualized", z)
        results["partial_r"] = np.corrcoef(resid.T)[0, 1]
        results["raw_far_rebound"] = ci(
            donor_table(df, "raw")[5] - donor_table(df, "raw")[4]
        )
        results["centered_far_rebound"] = ci(donor_table(df)[5] - donor_table(df)[4])
        pd.DataFrame(curves).query('arm!="external_recheck"').to_csv(
            R / (p + "_extra_curve.csv"), index=False
        )
        results.pop("external_recheck")
        dump(R / (p + "_extra.json"), results)
        print(
            p,
            {
                k: round(v["mean"], 4) if isinstance(v, dict) else round(v, 4)
                for k, v in results.items()
            },
        )
    dump(P / "lookup_audit.json", audit)
    print(audit)


if __name__ == "__main__":
    main()
