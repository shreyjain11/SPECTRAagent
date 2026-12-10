"""Recompute the fixed generation-length comparisons from their receipts and decoded output."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse


def token_digest(tokens):
    return hashlib.sha256(json.dumps(tokens,separators=(",",":")).encode()).hexdigest()


def metrics(prediction, observation):
    difference=np.abs(prediction-observation)
    return {"Within 0.10":float(np.mean(difference<=.10)), "Delta MAE":float(difference.mean()),
            "Sign accuracy":float(np.mean(.5+.5*np.sign(prediction)*np.sign(observation))),
            "Pearson delta":float(np.corrcoef(prediction,observation)[0,1])}


def verify(stage, run, materials=None):
    audit = run if (run/"data").is_dir() else run/"audit"
    data = audit/"data"
    if materials is None:
        materials = run/".local/work" if audit!=run else run/".cache/work"
    table=np.load(materials/f"{stage}-panel.npz")
    outcomes=np.load(materials/f"{stage}-outcomes.npz")
    genes=table["genes"]
    targets=table["targets"][:12]
    rows=pd.Index(outcomes["keys"]).get_indexer(targets)
    all_genes=pd.Index(outcomes["genes"])
    selected=np.flatnonzero(all_genes.isin(genes))
    idx=all_genes[selected].get_indexer(genes)
    assert min(rows)>=0 and min(idx)>=0
    observed=outcomes["expression"][np.ix_(rows,selected[idx])]-table["control_truth"]
    baseline=table["base"]-table["control"]
    history={}
    scores={}
    result={}
    original_summary=json.loads((audit/"results"/f"{stage}-summary.json").read_bytes())
    published=json.loads((audit/"results/A-publisher-length.json").read_bytes()) if stage=="A" else None
    for budget in ([256,1024,8192] if published else [256,1024]):
        receipts=pd.read_csv(data/f"{stage}-prediction-receipts-{budget}.tsv",sep="\t").iloc[:12].set_index("key")
        corrections=sparse.load_npz(data/f"{stage}-decoded-{budget}.npz").tocsr()
        lengths=[]
        values=[]
        stops=0
        for i,target in enumerate(targets):
            key=hashlib.sha256(("cg-retro-condition-v1/"+target).encode()).hexdigest()[:16]
            candidates=[materials/"generations"/f"{stage}-{key}-{budget}.json",run/".local/remote-inputs/generations"/f"{stage}-{key}-{budget}.json"]
            original=json.loads(next(p for p in candidates if p.is_file()).read_bytes())
            stream=original["tokens"]
            rec=receipts.loc[key]
            assert original["revision"]==rec.revision and token_digest(stream)==rec.token_sha256
            assert original["prompt_sha256"]==rec.prompt_sha256 and len(stream)==int(rec.token_count)
            assert stream[:len(history.get(key,[]))]==history.get(key,[])
            history[key]=stream
            lengths.append(len(stream))
            stops+=bool(original["stopped"])
            kept=genes!=target
            pred=baseline+corrections.getrow(i).toarray()[0]
            values.append(metrics(pred[kept],observed[i,kept]))
        agg={m:float(np.mean([x[m] for x in values])) for m in values[0]}
        scores[budget]=values
        if published:
            for name,mean in agg.items():
                np.testing.assert_allclose(mean,published["budget_or_baseline_means"][str(budget)][name],atol=1e-8,rtol=0)
        result[str(budget)]={"conditions":len(values),"stopped":stops,"minimum_tokens":min(lengths),
            "median_tokens":float(np.median(lengths)),"maximum_tokens":max(lengths),"scores":agg}
    sensitivity=original_summary["length_sensitivity"]
    gain=float(np.mean([b["Within 0.10"]-a["Within 0.10"] for a,b in zip(scores[256],scores[1024])]))
    np.testing.assert_allclose(gain,sensitivity["mean_accuracy_change"],atol=1e-8,rtol=0)
    assert result["1024"]["stopped"]==sensitivity["early_stops_at_1024"]
    result["reproduced_1024_minus_256_within_tolerance"]=gain
    if published:
        assert result["8192"]["stopped"]==published["end_markers"]
        for budget in (256,1024):
            for metric in scores[8192][0]:
                diff=np.array([a[metric]-b[metric] for a,b in zip(scores[8192],scores[budget])])
                rng=np.random.default_rng(4056)
                means=diff[rng.integers(len(diff),size=(12000,len(diff)))].mean(axis=1)
                expected=published["8192_minus_shorter"][str(budget)][metric]
                np.testing.assert_allclose(diff.mean(),expected["mean"],atol=1e-8,rtol=0)
                np.testing.assert_allclose(np.quantile(means,[.005,.995]),expected["interval99"],atol=1e-8,rtol=0)
    result["longer_outputs_match_complete_shorter_prefixes"]=12
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("run",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--materials",type=Path,help="Reconstructed panels, observations and the generations directory.")
    args=parser.parse_args()
    results={stage:verify(stage,args.run,args.materials) for stage in "AB"}
    args.output.write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    print("Verified both 12-case length panels and the K562 publisher-budget check.")
