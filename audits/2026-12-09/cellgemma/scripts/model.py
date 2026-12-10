"""Run the released CellGemma checkpoint on frozen historical condition IDs only."""
import argparse
import hashlib
import json
import os
import time
from pathlib import Path

import numpy as np

REV = "6212145e0131d3744171739ea5232afc6aaa7c76"
PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)


def sha(value):
    return hashlib.sha256(value.encode()).hexdigest()


def prompts(study, work, source):
    panel = np.load(work / f"{study}-panel.npz")
    kg = json.loads((source / "kg.json").read_text())
    genes = panel["genes"]
    def ranked(x):
        return " ".join(genes[i] for i in np.argsort(x)[::-1][:1000] if x[i]>0)
    ctrl, base = ranked(panel["control"]),ranked(panel["base"])
    return [(sha("cg-retro-condition-v1/"+g)[:16],
             f"<bos><|turn>user\n{PREAMBLE}\n\nGene knockdown: {kg[g].strip()}\n\n"
             f"Source: {ctrl}\n\nMean Global prediction: {base}\nTarget: <turn|>\n<|turn>model\n")
            for g in panel["targets"]]


def run(args):
    import torch
    from transformers import AutoModelForCausalLM, AutoTokenizer
    if args.study=="B" and not (args.work / "B-open.json").exists():
        raise RuntimeError("The independent confirmation panel must be released first")
    rows=prompts(args.study,args.work,args.source)
    if args.limit:
        rows=rows[:args.limit]
    rows=rows[args.offset:]
    out=args.work / "generations";out.mkdir(exist_ok=True)
    rows=[(k,s) for k,s in rows if not (out/f"{args.study}-{k}-{args.tokens}.json").exists()]
    if not rows:
        return
    cpu=args.device=="cpu"
    if cpu:
        torch.set_num_threads(args.threads)
    t0=time.monotonic()
    tok=AutoTokenizer.from_pretrained(args.weights,local_files_only=True,padding_side="left")
    torch.manual_seed(20261209)
    device=torch.device(args.device)
    model=AutoModelForCausalLM.from_pretrained(args.weights,dtype=torch.bfloat16,
            device_map=args.device,local_files_only=True,attn_implementation="sdpa").eval()
    lookup=None
    if args.lookup_proof:
        from lookup_cache import Lookup
        lookup=Lookup(args.weights,args.lookup_proof)
        model.get_per_layer_input_embeddings().register_forward_pre_hook(lookup.hook)
    print("load seconds",round(time.monotonic()-t0,2),flush=True)
    ends=[tok.eos_token_id,tok.convert_tokens_to_ids("<turn|>")]
    for start in range(0,len(rows),args.batch):
        cases=rows[start:start+args.batch]
        inputs=tok([x[1] for x in cases],padding=True,add_special_tokens=False,return_tensors="pt").to(device)
        then=time.monotonic()
        with torch.inference_mode():
            pred=model.generate(**inputs,max_new_tokens=args.tokens,do_sample=True,temperature=.7,
                                eos_token_id=ends,pad_token_id=tok.pad_token_id)
        elapsed=time.monotonic()-then
        for (key,prompt), seq in zip(cases,pred[:,inputs.input_ids.shape[1]:].cpu().tolist()):
            n=next((i+1 for i,s in enumerate(seq) if s in ends),len(seq))
            seq=seq[:n]
            text=tok.decode(seq,skip_special_tokens=True).strip()
            obj=dict(study=args.study,key=key,budget=args.tokens,token_count=n,stopped=seq[-1] in ends,
                   prompt_sha256=sha(prompt),token_sha256=sha(json.dumps(seq,separators=(",",":"))),
                   text=text,revision=REV,backend="transformers",dtype="bfloat16",
                   batch=len(cases),seconds=round(elapsed,2),tokens=seq)
            if lookup is not None:
                assert lookup.seen
                obj["verified_lookups"]={"unique_token_ids":len(lookup.seen),"available_blocks":len(lookup.known),"unchecked_rows_used":0}
            dest=out/f"{args.study}-{key}-{args.tokens}.json"
            tmp=dest.with_suffix(".tmp");tmp.write_text(json.dumps(obj));tmp.replace(dest)
        print("conditions completed",start+len(cases),"batch seconds",round(elapsed,2),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("study",choices=["A","B"])
    for s in ("weights","work","source"):
        p.add_argument("--"+s,type=Path,required=True)
    p.add_argument("--device",choices=["cuda","cpu"],default="cuda")
    p.add_argument("--batch",type=int,default=8)
    p.add_argument("--lookup-proof",type=Path)
    p.add_argument("--threads",type=int,default=4)
    p.add_argument("--tokens",type=int,choices=[8,256,1024],default=256)
    p.add_argument("--limit",type=int)
    p.add_argument("--offset",type=int,default=0)
    run(p.parse_args())
