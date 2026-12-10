"""Read measured expression only for the requested role and fixed historical panel."""
import argparse
import json

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from common import *


def label_metadata(study, reference):
    if study == "A":
        p = SOURCE / ("k562-ref.h5ad" if reference else "k562-bulk.h5ad")
        with h5py.File(p) as h:
            ids = column(h["obs"], "gene_transcript").astype(str)
            symbols = np.array([x.split("_")[1].upper() for x in ids])
            genes = np.char.upper(column(h["var"], "gene_name").astype(str))
        return p, ids, symbols, genes
    p = SOURCE / ("arc-train.h5ad" if reference else "arc-test.h5ad")
    with h5py.File(p) as h:
        obs, var = h["obs"], h["var"]
        ids = column(obs, obs.attrs.get("_index", "_index")).astype(str)
        symbols = np.char.upper(column(obs, "target_gene").astype(str))
        gene_field = next((key for key in ("gene_name", "gene_symbol", "feature_name") if key in var), var.attrs.get("_index", "_index"))
        genes = np.char.upper(column(var, gene_field).astype(str))
    return p, ids, symbols, genes


def profiles(study, reference, role, save=True):
    p, ids, symbols, genes = label_metadata(study, reference)
    depth = STUDIES[study][1]
    allowed = set(arc_split("Training" if reference else "Test"))
    groups = np.full(len(ids), "", dtype=object)
    controls = symbols == "NON-TARGETING"
    fold = np.full(len(ids), -1)
    fold[controls] = masks(ids[controls])
    # The same cell identifier always has the same role, even across H1 files.
    if role == "reference":
        groups[np.isin(symbols, list(allowed))] = symbols[np.isin(symbols, list(allowed))]
        groups[fold == 0] = "@reference_control"
    elif role == "inputs":
        groups[fold == 1] = "@input_control"
        for i in (2, 3, 4):
            groups[fold == i] = f"@outcome_control{i}"
    elif role == "outcomes":
        if study == "B" and not (ROOT / "frozen" / "confirmation.json").exists():
            raise RuntimeError("Open B only after writing its confirmation notice and panel gates")
        groups[np.isin(symbols, list(allowed))] = symbols[np.isin(symbols, list(allowed))]
    else:
        raise ValueError(role)
    keys = sorted(set(groups) - {""})
    lookup = {k: i for i, k in enumerate(keys)}
    labels = np.array([lookup.get(s, -1) for s in groups])
    sums = np.zeros((len(keys), len(genes)), np.float64)
    n = np.bincount(labels[labels >= 0], minlength=len(keys))
    with h5py.File(p) as h:
        X = h["X"]
        if study == "A":
            for i, key in enumerate(keys):
                idx = np.flatnonzero(groups == key)
                sums[i] = normalized(X[idx], depth).mean(axis=0)
        else:
            if not isinstance(X, h5py.Group) or X.attrs.get("encoding-type") != "csr_matrix":
                raise ValueError("Unexpected H1 count layout")
            ptr = X["indptr"][:]
            for start in range(0, len(labels), 768):
                stop = min(start+768, len(labels))
                rows = np.flatnonzero(labels[start:stop] >= 0)
                if not len(rows):
                    continue
                # During input preparation perform bounded reads of control rows only.
                if role == "inputs":
                    cuts = np.split(rows, np.flatnonzero(np.diff(rows) != 1) + 1)
                else:
                    cuts = [np.arange(stop-start)]
                for chunk in cuts:
                    lo, hi = start + chunk[0], start + chunk[-1] + 1
                    a, b = ptr[lo], ptr[hi]
                    Xc = sparse.csr_matrix((X["data"][a:b], X["indices"][a:b], ptr[lo:hi+1]-a),
                                           shape=(hi-lo, len(genes)))
                    used = np.flatnonzero(labels[lo:hi] >= 0)
                    selector = sparse.csr_matrix((np.ones(len(used)), (labels[lo:hi][used], used)),
                                                  shape=(len(keys), hi-lo))
                    sums += (selector @ Xc).toarray()
            sums = normalized(sums, depth)
    assert len(keys) and (n > 0).all()
    if save:
        np.savez_compressed(WORK / f"{study}-{role}.npz", genes=genes, keys=np.array(keys),
                            expression=sums, counts=n)
        # Compact record of exact source populations, with reproducible row-level joins.
        profile_log = [{"group": k if k.startswith("@") else cond_key(k),
                        "rows": int((groups == k).sum()),
                        "source_ids_sha256": digest("\n".join(sorted(ids[groups == k])))} for k in keys]
        record(PROV / f"{study}-{role}-sources.json", {"file": p.name, "role": role,
                "source_groups": profile_log, "file_rows": len(ids), "file_columns": len(genes)})
    return genes, keys, sums


def matrices(study):
    return [np.load(WORK / f"{study}-{role}.npz", allow_pickle=False) for role in ("reference", "inputs")]


def build_panel(study):
    ref, inp = matrices(study)
    h = np.load(WORK / "B-reference.npz", allow_pickle=False)
    decoder, depth = STUDIES[study]
    vocab = set(json.loads((SOURCE / f"{decoder}-mean_delta_global.json").read_text()))
    # Native assay readouts. One-to-one joins only; retain coverage and excluded keys in the gate.
    rg, ig, hg = (f["genes"].tolist() for f in (ref, inp, h))
    from collections import Counter
    cr, ci, ch = map(Counter, (rg, ig, hg))
    genes = [g for g in ig if ci[g] == cr[g] == 1 and g in vocab]
    idxr, idxi, idxh = ({g:i for i,g in enumerate(names)} for names in (rg,ig,hg))
    ir = [idxr[g] for g in genes]
    ii = [idxi[g] for g in genes]
    ctlidx = inp["keys"].tolist().index("@input_control")
    ctrl = inp["expression"][ctlidx, ii]
    def bank(obj):
        k = obj["keys"].tolist()
        e = obj["expression"]
        return e[[i for i,x in enumerate(k) if not x.startswith("@")]] - e[k.index("@reference_control")]
    def recurrence(delta):
        return np.abs(np.mean(np.where(np.abs(delta) >= .03, np.sign(delta), 0), axis=0))
    ref_delta = bank(ref)[:, ir]
    h_delta = bank(h)
    h_rec = recurrence(h_delta)
    h_control = h["expression"][h["keys"].tolist().index("@reference_control")]
    h_rank = rank01(h_control)
    common = np.array([ch[g] == 1 for g in genes])
    rec = recurrence(ref_delta)
    H = np.array([h_rec[idxh[g]] if ok else np.nan for g,ok in zip(genes,common)])
    V = np.array([h_rank[idxh[g]] if ok else np.nan for g,ok in zip(genes,common)])
    controls = inp["expression"][:, ii]
    ctrl_measured = np.mean(controls[[i for i,s in enumerate(inp["keys"]) if s.startswith("@outcome")]],axis=0)
    variability = controls[1:].std(axis=0)  # keys are sorted with input_control first
    _, _, symbols, _ = label_metadata(study, False)
    kg = json.loads((SOURCE / "kg.json").read_text())
    training = arc_split("Training")
    targets = sorted(set(arc_split("Test")) & set(symbols), key=cond_key)
    assert set(targets).issubset(kg)
    def neighbors(g):
        return {x.split()[2] for x in kg.get(g,"").splitlines()[1:] if len(x.split())==3 and x.split()[1]=="functional"}
    nn = [neighbors(g) for g in training]
    K, degrees = [], []
    for t in targets:
        n = neighbors(t)
        K.append(max(len(n&v)/max(1,len(n|v)) for v in nn))
        degrees.append(len(n))
    input_rank = rank01(inp["expression"][ctlidx])
    E = np.array([input_rank[idxi[t]] if ci[t]==1 else np.nan for t in targets])
    prior = ref_delta.mean(axis=0)
    base = np.maximum(ctrl+prior,0)
    rr = {"R":rec,"H":H,"V":V,"K":np.asarray(K),"E":E}
    sz = {"R":.01,"H":.01,"V":.001,"K":.005,"E":.001}
    panel = dict(genes=np.array(genes), targets=np.array(targets), control=ctrl, base=base, prior=prior,
                 control_truth=ctrl_measured, variability=variability, controls=controls,
                 degree=np.array(degrees), **rr)
    gates = {}
    feature_rows = []
    for ax,x in rr.items():
        lvl = levels(x,5,sz[ax])
        panel["L"+ax] = lvl
        stats = []
        for j in range(1,6):
            v=x[lvl==j]
            stats.append({"level":j,"units":len(v),"min":float(v.min()) if len(v) else None,
                          "median":float(np.median(v)) if len(v) else None,"max":float(v.max()) if len(v) else None})
        n = len(targets)
        m = [i["units"] for i in stats]
        gene_axis = ax in "RHV"
        precision = 2.576*(.13/np.sqrt(n) if gene_axis else .18*np.sqrt(1/max(1,m[0])+1/max(1,m[-1])))
        uniq,cnt = np.unique(np.round(x[np.isfinite(x)]/sz[ax]),return_counts=True)
        separated = min(m)>0 and all(stats[i]["median"]<stats[i+1]["median"] for i in range(4))
        passed = (len(uniq)>=10 and separated and min(m)>=(100 if gene_axis else 12)
                  and (not gene_axis or n>=75) and precision<=(.04 if gene_axis else .17))
        gates[ax]={"passed":bool(passed),"levels":stats,"discrete_values":len(uniq),"resolution":sz[ax],
                   "tied_units":int(cnt[cnt>1].sum()),"unknown":int((lvl==0).sum()),
                   "distinct_conditions":n,"planned_99pct_half_width":float(precision)}
        keys = list(map(readout_key,genes)) if gene_axis else list(map(cond_key,targets))
        feature_rows.extend((study,ax,key,float(a),int(b)) for key,a,b in zip(keys,x,lvl))
    panel["evaluation_control_count"] = np.array([inp["counts"][i] for i,s in enumerate(inp["keys"]) if s.startswith("@outcome")])
    np.savez_compressed(WORK / f"{study}-panel.npz", **panel)
    pd.DataFrame(feature_rows,columns=["study","axis","unit_key","similarity","level"]).to_csv(
        DATA / f"{study}-prospective.tsv.gz",sep="\t",index=False,float_format="%.9g",compression={"method":"gzip","mtime":0})
    record(PROV / f"{study}-panel.json",{"study":study,"readouts":len(genes),"assayed":len(ig),
           "unique_eligible":len(genes),"ambiguous_evaluation_symbols":sorted(g for g,v in ci.items() if v>1),
           "ambiguous_reference_symbols":sorted(g for g,v in cr.items() if v>1),
           "unmeasured_test_keys":sorted(cond_key(g) for g in set(arc_split("Test"))-set(targets)),
           "scored_candidate_counts":n,"reference_conditions":len(ref_delta),"common_training_conditions":len(h_delta),
           "source_split_training_ids":len(training),"gates":gates})


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("study",choices=["A","B"])
    a.add_argument("role",choices=["reference","inputs","panel","outcomes"])
    args=a.parse_args()
    if args.role=="panel":
        build_panel(args.study)
    else:
        profiles(args.study,args.role=="reference",args.role)
