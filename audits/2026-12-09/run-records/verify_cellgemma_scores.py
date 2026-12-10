"""Check the study scores directly against generated-token receipts, decoded corrections and observed profiles."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse


def digest(value):
    return hashlib.sha256(value.encode()).hexdigest()


def read_tsv(path):
    return pd.read_csv(path, sep="\t")


def unique_index(frame, keys):
    indexed=frame.set_index(keys)
    if not indexed.index.is_unique:
        raise ValueError(f"Duplicate records for {keys}")
    return indexed


def verify(stage, run, materials=None):
    audit = run if (run/"data").is_dir() else run/"audit"
    data = audit/"data"
    if materials is None:
        materials = run/".local/work" if audit!=run else run/".cache/work"
    snapshot = audit/"frozen/confirmation.json"
    if stage == "B" and not snapshot.is_file():
        raise ValueError("The confirmation set has not been released")
    panel = np.load(materials / f"{stage}-panel.npz")
    truth = np.load(materials / f"{stage}-outcomes.npz")
    targets, genes = panel["targets"], panel["genes"]
    source_rows = pd.Index(truth["keys"]).get_indexer(targets)
    all_columns = pd.Index(truth["genes"])
    matching = np.flatnonzero(all_columns.isin(genes))
    selected_columns = all_columns[matching]
    if not pd.Index(genes).is_unique or not selected_columns.is_unique:
        raise ValueError("Ambiguous readout in the scored set")
    positions = selected_columns.get_indexer(genes)
    if min(source_rows) < 0 or min(positions) < 0:
        raise ValueError("Incomplete observed profile alignment")
    source_cols = matching[positions]
    observed = truth["expression"][np.ix_(source_rows, source_cols)] - panel["control_truth"]
    fixed = panel["base"] - panel["control"]
    corrections = sparse.load_npz(data / f"{stage}-decoded-256.npz").tocsr()
    if corrections.shape != observed.shape:
        raise ValueError("Prediction and observation shape mismatch")
    receipts = unique_index(read_tsv(data / f"{stage}-prediction-receipts-256.tsv"),"key")
    table = unique_index(read_tsv(data / f"{stage}-condition-scores.tsv.gz"),["condition_key","method","metric"])
    s_levels = read_tsv(data / f"{stage}-S-prospective.tsv.gz").level.to_numpy()
    m_levels = read_tsv(data / f"{stage}-M-prospective.tsv.gz").levels_5.to_numpy()
    family = {"S":{"levels":s_levels, "index":{}, "kind":"within_0.10"},
              "M":{"levels":m_levels, "index":{}, "kind":"absolute_error"}}
    for axis, spec in family.items():
        rows = read_tsv(data / f"{stage}-{axis}-scores.tsv.gz")
        primary = rows[(rows.n_levels == 5) & (rows.analysis == "primary")]
        spec["index"] = unique_index(primary[primary.method != "Untreated placebo"],["unit_key","method","level"])
    direct, level_error, token_counts = [], [], []
    seen = {}
    comparisons = {}
    for i,target in enumerate(targets):
        key = digest("cg-retro-condition-v1/"+target)[:16]
        raw_file = materials / "generations" / f"{stage}-{key}-256.json"
        raw = json.loads(raw_file.read_text())
        receipt = receipts.loc[key]
        if raw["revision"] != receipt.revision or digest(json.dumps(raw["tokens"],separators=(",",":"))) != receipt.token_sha256:
            raise ValueError("Token receipt mismatch")
        token_counts.append(len(raw["tokens"]))
        mask = genes != target
        expected = observed[i,mask]
        for method, shift in (("CellGemma", fixed+corrections.getrow(i).toarray()[0]),
                              ("Calibration mean", fixed),("No change",np.zeros_like(fixed))):
            pred = shift[mask]
            delta = np.abs(pred-expected)
            scores = {"Delta MAE":delta.mean(), "Within 0.10":np.mean(delta<=.10),
                      "Sign accuracy":np.mean(.5+.5*np.sign(pred)*np.sign(expected)),
                      "Pearson delta":np.corrcoef(pred,expected)[0,1] if pred.std()>0 and expected.std()>0 else np.nan}
            for name, value in scores.items():
                saved = table.loc[(key,method,name),"value"]
                if np.isnan(value) != np.isnan(saved):
                    raise ValueError("A score changed between defined and undefined")
                if np.isfinite(value):
                    direct.append(abs(saved-value))
                    seen.setdefault((method,name), []).append(float(value))
            for axis, spec in family.items():
                ends = {}
                for band in range(1,6):
                    subset = spec["levels"][mask] == band
                    if not subset.any():
                        continue
                    mean = (delta[subset]<=.10).mean() if axis=="S" else delta[subset].mean()
                    saved = spec["index"].loc[(key,method,band),"value"]
                    level_error.append(abs(saved-mean))
                    if band in (1,5):
                        ends[band] = float(mean)
                if len(ends) == 2:
                    comparisons.setdefault((axis,method),{})[key]=(ends[1],ends[5])
    if len(receipts) != len(targets) or max(direct)>2e-6 or max(level_error)>2e-6:
        raise ValueError(f"Independent score discrepancy: {len(receipts)}, {max(direct)}, {max(level_error)}")
    original = json.loads((audit/"results"/f"{stage}-summary.json").read_text())["final_eight_candidate_intervals"]
    endpoint_checks = {}
    for (axis,method), by_key in comparisons.items():
        pairs=np.array([by_key[k] for k in sorted(by_key)])
        signed=(pairs[:,1]-pairs[:,0])*(1 if axis=="S" else -1)
        rng=np.random.default_rng(3921)
        draws=signed[rng.integers(len(signed),size=(12000,len(signed)))].mean(axis=1)
        bounds=np.quantile(draws,[.05/16,1-.05/16])
        if method=="CellGemma" and not np.allclose(bounds,original["S2" if axis=="S" else "M"],rtol=0,atol=2e-6):
            raise ValueError("Family-adjusted interval differs from the frozen study")
        endpoint_checks.setdefault(axis,{})[method]={
            "low_stability":float(pairs[:,0].mean()),"high_stability":float(pairs[:,1].mean()),
            "contrast":float(signed.mean()),"family_adjusted_99_375pct_interval":bounds.tolist()}
    return {"conditions":len(targets),"readouts_before_self_exclusion":len(genes),
            "ambiguous_raw_readout_identifiers":all_columns[all_columns.duplicated()].nunique(),
            "retained_ambiguous_readout_identifiers":0,
            "token_streams_bound_to_receipts":len(token_counts),"tokens_min_median_max":[min(token_counts),float(np.median(token_counts)),max(token_counts)],
            "finite_whole_profile_scores_checked":len(direct),"max_absolute_whole_profile_difference":float(max(direct)),
            "condition_by_stability_or_dispersion_level_scores_checked":len(level_error),"max_absolute_level_score_difference":float(max(level_error)),
            "independent_quintile_endpoints":endpoint_checks,
            "endpoint_definitions":{"S":"Fraction of errors within 0.10, high stability minus low stability.",
                                    "M":"Mean absolute error, low stability minus high stability. Confidence intervals resample complete conditions."},
            "mean_over_conditions":{method:{metric:float(np.mean(vals)) for (m,metric),vals in seen.items() if method==m}
                                    for method in ("CellGemma","Calibration mean","No change")}}


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("stage",choices=["A","B"])
    parser.add_argument("run",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--materials",type=Path,help="Reconstructed panels, observations and the generations directory.")
    args=parser.parse_args()
    result=verify(args.stage,args.run,args.materials)
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(args.stage, result["token_streams_bound_to_receipts"], "generated token streams checked")
