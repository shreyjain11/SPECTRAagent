"""Finish review. Run after validate.py full and the analysis on the same verified cache."""

import json
import hashlib
import numpy as np
import pandas as pd
import scipy.sparse as sp
import h5py
from linkage import getcat, varids, load
from sources import D, P, verify, dump
from panel import R


def intersection(genes, intervals):
    """Test any overlap, including a partial overlap across a core boundary."""
    count = 0
    for chrom, part in genes.groupby("chrom"):
        b = intervals[intervals.chrom.eq(chrom)]
        starts = np.searchsorted(np.sort(b.s), part.end)
        ends = np.searchsorted(np.sort(b.e), part.start, side="right")
        count += int((starts > ends).sum())
    return count


def logs(x):
    return np.log2(1 + 1e6 * x / x.sum(axis=1)[:, None])


def standardized(x):
    return (x - x.mean(axis=1)[:, None]) / x.std(axis=1)[:, None]


def fingerprints(raw, obs, columns):
    """Only internal fingerprints of common genes. Never export profiles or fingerprints."""
    x = raw["X"]
    n, m = x.attrs["shape"]
    ptr = x["indptr"][:]
    keep = np.zeros(n, bool)
    keep[obs.i] = True
    seen, low = set(), 0
    for lo in range(0, n, 4096):
        hi = min(n, lo + 4096)
        which = keep[lo:hi]
        if not which.any():
            continue
        u = slice(ptr[lo], ptr[hi])
        a = sp.csr_matrix(
            (x["data"][u], x["indices"][u], ptr[lo : hi + 1] - ptr[lo]),
            shape=(hi - lo, m),
        )[which][:, columns].toarray()
        for row in a:
            if np.count_nonzero(row) < 20:
                low += 1
                continue
            seen.add(hashlib.sha256(row.astype("<i8").tobytes()).digest())
    return seen, low


def run():
    verify()
    c = pd.read_csv(P / "conditions.csv")
    ref = pd.read_csv(P / "reference_genes.csv.gz")
    mm = pd.read_csv(P / "metacells.csv")
    cell = load("cells.pkl")
    used = cell[cell.mc.isin(mm.mc)]
    assert used.index.is_unique and set(used.mc) == set(mm.mc)
    assert used.groupby("mc").sub.nunique().eq(1).all()
    # Independent role assignment per version contract, without the analysis role table.
    assert (
        "FOLD_1: Cross-validation model holding out `fold3` (valid) and `fold4`"
        in (D / "client.py").read_text()
    )
    bed = pd.read_csv(D / "bor.gz", sep="\t", names=["chrom", "s", "e", "fold"])
    held = bed.fold.isin(["fold3", "fold4"])
    assert (
        bed.loc[ref.train]
        .fold.isin(["fold0", "fold1", "fold2", "fold5", "fold6", "fold7"])
        .all()
    )
    assert intersection(ref, bed[held]) == 0
    with h5py.File(D / "mc.h5ad") as h:
        assert np.array_equal(getcat(h, "obs/_index")[mm.row], mm.mc)
        atlas = varids(h)
        assert np.array_equal(atlas[ref.col], ref.gene)
        mc = h["X"][:][mm.row].astype("f8")
        atlas_X = pd.DataFrame(mc).groupby(mm.ct).sum().loc[c.celltype].to_numpy()
        sim = np.corrcoef(logs(atlas_X[:, ref.col]))
    keys = pd.read_csv(P / "cache_map.csv.gz").set_index("row")
    orig = load("s2f/fold4/cache/scores_rna.pkl")["r4"]["ref-FOLD_1"]["lp"]
    assert orig.shape == (2712, 21) and np.isfinite(orig).all()
    report = dict(
        atlas_members=len(used),
        training_coordinate_genes=len(ref),
        atlas_membership_terms=mc.shape[0] * len(ref),
        held_core_overlaps=0,
        scope="External counts. Identity of provider training counts is not assumed.",
    )
    panels = {p: pd.read_csv(P / f"{p}_genes.csv") for p in "AB"}
    shared = sorted(set(panels["A"].gene) & set(panels["B"].gene))
    profiles, sums, maps = {}, {}, []
    mapping = pd.read_csv("spec/mapping.csv", dtype=str)
    for p, genes in panels.items():
        t = keys.loc[genes.row]
        assert np.array_equal(t.gene, genes.gene)
        assert bed.loc[t.test].fold.eq("fold4").all()
        assert intersection(t, bed[~bed.fold.eq("fold4")]) == 0
        info = pd.read_csv(D / f"{p}_eligible.csv")
        assert not set(info.cell).intersection(used.index)
        assert info.i.is_unique
        with h5py.File(D / f"{p}.h5ad") as h:
            assert np.array_equal(varids(h["raw"])[genes.feature], genes.gene)
            assert np.array_equal(
                getcat(h, "obs/" + h["obs"].attrs["_index"])[info.i], info.cell
            )
            typ = getcat(h, "obs/cell_type_ontology_term_id")[info.i]
            lut = {
                "CL:" + v: r.target
                for _, r in mapping.iterrows()
                for v in r[p].split("|")
            }
            assert np.array_equal(pd.Series(typ).map(lut), info.target)
            maps.append(
                info.assign(cohort=p, name=getcat(h, "obs/cell_type")[info.i])
                .groupby(["cohort", "target", "cell_type_ontology_term_id", "name"])
                .agg(cells=("i", "size"), donors=("d", "nunique"))
                .reset_index()
            )
            profiles[p], low = fingerprints(
                h["raw"], info, genes.set_index("gene").loc[shared].feature.to_numpy()
            )
        matched = pd.read_csv(R / f"{p}_matched.csv")
        a = np.load(D / f"{p}_aggregate.npz", allow_pickle=False)
        assert np.array_equal(a["genes"], genes.gene)
        sums[p] = a["Y"][:, genes.index[genes.gene.isin(shared)]][
            :, np.argsort(genes.loc[genes.gene.isin(shared), "gene"])
        ]
        main = genes[genes.main]
        X = logs(a["Y"][:, main.index])
        Y = X - pd.DataFrame(X).groupby(matched.d).transform("mean").to_numpy()
        ag = logs(np.exp2(orig[main.row].T.astype(float)) - 1)
        ag_center = ag - ag.mean(axis=0)
        length = np.log1p((t.end - t.start).to_numpy()[genes.main])
        alt = np.stack([ag[np.arange(21) != i].mean(axis=0) for i in range(21)])
        z = pd.read_csv(R / f"{p}_scores.csv.gz")
        assert np.array_equal(c.celltype.to_numpy()[z.si], z.source)
        assert np.array_equal(c.celltype.to_numpy()[z.ti], z.target)
        assert np.array_equal(matched.target.to_numpy()[z.k], z.target)
        assert np.array_equal(matched.d.to_numpy()[z.k], z.d)
        assert np.all(z.zero == 0)
        lookup = pd.read_csv(P / f"{p}_lookup_keys.csv")
        assert np.array_equal(lookup.gene, main.gene) and np.array_equal(
            atlas[lookup.ref_col], main.gene
        )
        ext = logs(atlas_X[:, lookup.ref_col])
        compare = lambda x, y: standardized(x) @ standardized(y).T / x.shape[1]
        check = dict(
            r=compare(Y, ag_center)[z.k, z.si],
            raw=compare(X, ag)[z.k, z.si],
            agnostic=compare(X, alt)[z.k, z.ti],
            length=compare(Y, length[None, :])[z.k, 0],
            sim=sim[z.ti, z.si],
        )
        assert np.allclose(
            compare(Y, ag_center)[matched.k, matched.ti], matched.r, atol=1e-10, rtol=0
        )
        errors = {
            key: float(np.max(np.abs(z[key] - value))) for key, value in check.items()
        }
        assert max(errors.values()) < 1e-10
        ext_r = compare(Y, ext - ext.mean(axis=0))[z.k, z.si]
        series = (
            z.assign(external=ext_r)
            .groupby(["level", "d", "k"])
            .external.mean()
            .groupby(level=["level", "d"])
            .mean()
            .groupby(level="level")
            .mean()
        )
        saved = pd.read_csv(R / f"{p}_extra_curve.csv").query("arm=='external'")
        assert np.allclose(saved["mean"], series, atol=1e-10, rtol=0)
        report[p] = dict(
            assayed_rows=len(t),
            core_conflicts=0,
            atlas_full_cell_key_matches=0,
            cells_checked=len(info),
            cells_below_20_detected_shared_genes=low,
            distinct_cell_profiles=len(profiles[p]),
            primary_genes=len(main),
            matched_targets=len(matched),
            lookup_terms=len(mm) * len(main),
            model_condition_terms=21 * len(main),
            scored_pairs=len(z),
            unresolved_used_keys=0,
            max_absolute_difference=errors,
        )
    pd.concat(maps).to_csv(P / "mapped_labels.csv", index=False)
    AB = standardized(logs(sums["A"])) @ standardized(logs(sums["B"])).T / len(shared)
    report["overlap"] = dict(
        common_genes=len(shared),
        exact_shared_profiles_ge20=len(profiles["A"] & profiles["B"]),
        target_pairs=AB.size,
        maximum_r=AB.max(),
        n_above_0999=int((AB > 0.999).sum()),
    )
    assert AB.max() < 0.999 and not (profiles["A"] & profiles["B"])
    dump(P / "review_checks.json", report)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    run()
