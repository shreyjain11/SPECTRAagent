"""Exact-weight llama.cpp CPU fallback. Accept only frozen historical examples."""
import argparse
import concurrent.futures
import json
import time
import urllib.request
from pathlib import Path

from tokenizers import Tokenizer

from model import prompts, sha, REV


def run(args):
    if args.study=="B" and not (args.work/"B-open.json").is_file():
        raise RuntimeError("Confirmation panel is sealed")
    tok=Tokenizer.from_file(str(args.weights/"tokenizer.json"))
    rows=prompts(args.study,args.work,args.source)
    if args.limit:
        rows=rows[:args.limit]
    out=args.work/"generations";out.mkdir(exist_ok=True)
    def run_one(item):
        key,prompt=item
        dest=out/f"{args.study}-{key}-{args.tokens}.json"
        if dest.exists():
            return
        ids=tok.encode(prompt,add_special_tokens=False).ids
        req=dict(prompt=ids,n_predict=args.tokens,temperature=.7,top_k=64,top_p=.95,min_p=0,
                 samplers=["temperature","top_k","top_p"],seed=20261209,return_tokens=True,
                 cache_prompt=True,stop=["<turn|>"])
        request=urllib.request.Request(f"http://127.0.0.1:{args.port}/completion",
                          data=json.dumps(req).encode(),headers={"Content-Type":"application/json"})
        t=time.monotonic()
        with urllib.request.urlopen(request,timeout=args.timeout) as resp:
            o=json.load(resp)
        seq=o["tokens"]
        assert isinstance(seq,list) and len(seq)>0 and len(seq)<=args.tokens
        text=tok.decode(seq,skip_special_tokens=True).strip()
        obj=dict(study=args.study,key=key,budget=args.tokens,token_count=len(seq),
                 stopped=o.get("stop_type") in ("eos","word"),prompt_sha256=sha(prompt),
                 token_sha256=sha(json.dumps(seq,separators=(",",":"))),text=text,revision=REV,
                 backend="llama.cpp-b13132",dtype="bfloat16",seconds=round(time.monotonic()-t,2),
                 timings=o.get("timings",{}),tokens=seq)
        tmp=dest.with_suffix(".tmp");tmp.write_text(json.dumps(obj));tmp.replace(dest)
        print(key,args.tokens,len(seq),obj["seconds"],flush=True)
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        for _ in pool.map(run_one,rows):
            pass


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("study",choices=["A","B"])
    for s in ("source","work","weights"):
        p.add_argument("--"+s,type=Path,required=True)
    p.add_argument("--port",type=int,default=18763)
    p.add_argument("--jobs",type=int,default=2)
    p.add_argument("--tokens",type=int,choices=[8,256,1024],default=256)
    p.add_argument("--limit",type=int)
    p.add_argument("--timeout",type=int,default=1500)
    run(p.parse_args())
