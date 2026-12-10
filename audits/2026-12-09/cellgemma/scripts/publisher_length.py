"""Evaluate the published token cap on the original 12 K562 length cases."""
import argparse
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

from model import REV, prompts, run


def generate(args):
    if args.weights is None or args.source is None or args.work is None:
        raise ValueError("Generation requires --work, --source and --weights")
    end = 8 if args.offset == 0 else 12
    run(SimpleNamespace(study="A", device="cuda", tokens=8192, offset=args.offset, limit=end,
                        batch=end-args.offset, weights=args.weights, source=args.source,
                        work=args.work, lookup_proof=None))


def score():
    import numpy as np
    import pandas as pd
    from scipy import sparse
    from safetensors.numpy import load_file
    from common import DATA, PROV, RESULT, SOURCE, WORK, digest, record
    from decode import expression_corrections
    from score import load_data, mean_rows, pearson, signed, within_boot

    panel, obs, predictions = load_data("A", False)
    keys_and_prompts = prompts("A", WORK, SOURCE)[:12]
    keys = [key for key, _ in keys_and_prompts]
    coords = {g:i for i,g in enumerate(panel["genes"])}
    decoder = load_file(SOURCE / "k562-model.safetensors")
    short = pd.read_csv(DATA / "A-prediction-receipts-256.tsv", sep="\t").iloc[:12]
    medium = pd.read_csv(DATA / "A-prediction-receipts-1024.tsv", sep="\t")
    assert short.key.tolist() == medium.key.tolist() == keys
    corrections = []
    receipts = []
    for key, prompt in keys_and_prompts:
        obj = json.loads((WORK / "generations" / f"A-{key}-8192.json").read_text())
        assert obj["revision"] == REV and obj["prompt_sha256"] == digest(prompt)
        assert obj["key"] == key and obj["study"] == "A" and obj["budget"] == 8192
        tokens = obj["tokens"]
        assert 0 < len(tokens) == obj["token_count"] <= 8192
        def token_hash(seq):
            return hashlib.sha256(json.dumps(seq, separators=(",", ":")).encode()).hexdigest()
        assert token_hash(tokens) == obj["token_sha256"]
        correction, _ = expression_corrections(obj["text"], coords, panel["base"], decoder)
        assert np.isfinite(correction).all()
        corrections.append(correction)
        row = {k:obj[k] for k in ("key","budget","revision","token_count","stopped","prompt_sha256","token_sha256")}
        row["prefix_256_sha256"] = token_hash(tokens[:256])
        row["prefix_1024_sha256"] = token_hash(tokens[:1024])
        row["updated_coordinates"] = int(np.count_nonzero(correction))
        receipts.append(row)
    receipts = pd.DataFrame(receipts)
    receipts.to_csv(DATA / "A-prediction-receipts-8192.tsv", sep="\t", index=False)
    sparse.save_npz(DATA / "A-decoded-8192.npz", sparse.csr_matrix(corrections))
    n = len(keys)
    obs = obs[:n]
    keep = panel["targets"][:n,None] != panel["genes"][None,:]
    levels = pd.read_csv(DATA / "A-S-prospective.tsv.gz", sep="\t").level.to_numpy()
    base = predictions["Calibration mean"][:n]
    estimates = {"256":predictions["CellGemma"][:n], "1024":base+sparse.load_npz(DATA/"A-decoded-1024.npz").toarray(),
                 "8192":base+np.asarray(corrections), "Calibration mean":base, "No change":np.zeros_like(base)}
    metrics = {}
    rows = []
    curves = []
    for method, pred in estimates.items():
        errors = np.abs(pred-obs)
        hit = errors <= .10
        metrics[method] = {
            "Within 0.10": mean_rows(np.where(keep, hit, np.nan)),
            "Delta MAE": mean_rows(np.where(keep, errors, np.nan)),
            "Sign accuracy": mean_rows(np.where(keep, signed(pred, obs), np.nan)),
            "Pearson delta": pearson(pred, obs, keep),
        }
        for metric, values in metrics[method].items():
            rows.extend((key,method,metric,value) for key,value in zip(keys,values))
        for level in range(1,6):
            values = mean_rows(np.where(keep & (levels==level), hit, np.nan))
            curves.append((method,level,len(values),float(values.mean()),*within_boot(values)))
    pd.DataFrame(rows,columns=["condition_key","method_or_budget","metric","value"]).to_csv(
        DATA/"A-publisher-length-scores.tsv",sep="\t",index=False,float_format="%.10g")
    pd.DataFrame(curves,columns=["method_or_budget","level","n","mean","lower99","upper99"]).to_csv(
        DATA/"A-publisher-length-curves.tsv",sep="\t",index=False,float_format="%.10g")
    contrasts = {}
    for other in ("256","1024"):
        contrasts[other] = {}
        for metric, values in metrics["8192"].items():
            dif = values-metrics[other][metric]
            contrasts[other][metric] = {"mean":float(dif.mean()),"interval99":within_boot(dif)}
    record(RESULT/"A-publisher-length.json",{
        "role":"descriptive K562 development check, 12 conditions fixed in original design",
        "conditions":n,"maximum_budget":8192,"end_markers":int(receipts.stopped.sum()),
        "token_count_range":[int(receipts.token_count.min()),int(receipts.token_count.max())],
        "median_tokens":float(receipts.token_count.median()),
        "matching_primary_prefixes":int((receipts.prefix_256_sha256.to_numpy()==short.token_sha256.to_numpy()).sum()),
        "matching_1024_prefixes":int((receipts.prefix_1024_sha256.to_numpy()==medium.token_sha256.to_numpy()).sum()),
        "8192_minus_shorter":contrasts,
        "budget_or_baseline_means":{m:{metric:float(v.mean()) if np.isfinite(v).all() else None
                                       for metric,v in values.items()} for m,values in metrics.items()},
        "source_specification":"frozen/publisher_length.md"})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["generate","score"])
    parser.add_argument("--offset", type=int, choices=[0,8], default=0)
    for key in ("weights","source","work"):
        parser.add_argument("--"+key, type=Path)
    args = parser.parse_args()
    if args.mode == "generate":
        generate(args)
    else:
        score()
