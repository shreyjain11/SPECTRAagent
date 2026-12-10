"""Independently reconstruct the frozen tolerance test from profiles and sparse model outputs."""
import json
import numpy as np
import pandas as pd
from scipy.sparse import load_npz
from scipy.stats import rankdata

from common import DATA, PROV, RESULT, WORK, cond_key, record


def groups(values, count, step):
    ranks = rankdata(np.rint(values/step), method="average")
    return 1+np.floor(count*(ranks-.5)/len(values)).astype(int)


def percentile_rank(values):
    return (rankdata(values, method="average")-.5)/len(values)


def audit(study):
    panel = np.load(WORK/f"{study}-panel.npz")
    outcome = np.load(WORK/f"{study}-outcomes.npz")
    reference = np.load(WORK/f"{study}-reference.npz")
    labels = panel["targets"]
    genes = panel["genes"]
    observed_rows = pd.Index(outcome["keys"]).get_indexer(labels)
    def positions(native):
        lookup = {g:i for i,g in enumerate(native)}
        return [lookup[g] for g in genes]
    assert np.all(observed_rows >= 0)
    observed = outcome["expression"][np.ix_(observed_rows,positions(outcome["genes"]))] - panel["control_truth"]
    ref_keys = reference["keys"].tolist()
    responses = [i for i,k in enumerate(ref_keys) if not k.startswith("@")]
    ref_expr = reference["expression"][:,positions(reference["genes"])]
    shifts = ref_expr[responses] - ref_expr[ref_keys.index("@reference_control")]
    frequency = np.mean(np.abs(shifts)<=.10,axis=0)
    level = groups(frequency,5,.01)
    fixed = pd.read_csv(DATA/f"{study}-S-prospective.tsv.gz",sep="\t")
    np.testing.assert_array_equal(fixed.level,level)
    changes = load_npz(DATA/f"{study}-decoded-256.npz").toarray()
    estimated = panel["base"]-panel["control"]+changes
    valid = labels[:,None]!=genes[None,:]
    hit = np.abs(estimated-observed)<=.10
    codes = [cond_key(k) for k in labels]
    assert codes == sorted(codes)
    table = pd.read_csv(DATA/f"{study}-S-scores.tsv.gz",sep="\t")
    table = table[(table.n_levels==5)&(table.method=="CellGemma")]
    def fraction(select):
        included = valid & select[None,:]
        return (hit & included).sum(1)/included.sum(1)
    for band in range(1,6):
        saved = table[(table.analysis=="primary")&(table.level==band)].set_index("unit_key").loc[codes,"value"]
        np.testing.assert_allclose(fraction(level==band),saved,rtol=0,atol=6e-9)
    rank = percentile_rank(panel["control"])
    strata = groups(rank,5,.001)*10 + groups(percentile_rank(panel["variability"]),3,.001)
    overlap = [q for q in np.unique(strata) if min(((level==z)&(strata==q)).sum() for z in (1,5))>=5]
    by = lambda j: np.mean([fraction((level==j)&(strata==q)) for q in overlap],axis=0)
    differences = {"primary":fraction(level==5)-fraction(level==1),
                   "expression and noise matched":by(5)-by(1),
                   "high basal expression":fraction((level==5)&(rank>=.5))-fraction((level==1)&(rank>=.5))}
    observed_decision = json.loads((RESULT/f"{study}-S2-decision.json").read_text())
    final = json.loads((RESULT/f"{study}-summary.json").read_text())["final_eight_candidate_intervals"]["S2"]
    rng = np.random.default_rng(3921)
    boot = rng.integers(len(labels),size=(12000,len(labels)))
    verified = {}
    for name,values in differences.items():
        saved = table[table.analysis==name].pivot(index="unit_key",columns="level",values="value").loc[codes]
        np.testing.assert_allclose(values,saved[5]-saved[1],rtol=0,atol=1.1e-8)
        interval = np.quantile(values[boot].mean(1),[.05/16,1-.05/16])
        target = observed_decision["difference"] if name=="primary" else observed_decision["diagnostics"][name]
        np.testing.assert_allclose(values.mean(),target,rtol=0,atol=1e-8)
        if name=="primary":
            np.testing.assert_allclose(interval,final,rtol=0,atol=1e-8)
        verified[name] = {"endpoint_difference":float(values.mean()),"interval_99_375":interval.tolist()}
    return {"study":study,"conditions":len(labels),"readouts":len(genes),"evaluated_coordinates":int(valid.sum()),
            "all_primary_level_scores_reconstructed":len(labels)*5,"common_nuisance_strata":len(overlap),
            "level_readouts":[int((level==i).sum()) for i in range(1,6)],"reconstructed":verified,
            "diagnostic_scope":"Matched and upper-expression intervals are supplementary checks on previously frozen comparisons."}


if __name__=="__main__":
    record(PROV/"finish-numerical-replay.json",{s:audit(s) for s in ("A","B")})
