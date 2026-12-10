"""Apply the released expression decoder to saved, genuine model completions."""
import argparse

from safetensors.numpy import load_file
from scipy import sparse

from common import *
from model import prompts


def expression_corrections(text, index, base, w):
    signed = [[t[1:].upper() for t in text.split() if t.startswith(sign) and t[1:].upper() in index] for sign in "+-"]
    idx, features = [], []
    for is_up, group in zip((1.,0.), signed):
        for rank,g in enumerate(group):
            idx.append(index[g])
            features.append([is_up,rank,len(signed[0]),len(signed[1])]+[0.]*7+[1.,base[index[g]]])
    correction=np.zeros(len(index),dtype=np.float32)
    if idx:
        f=np.asarray(features,dtype=np.float32)
        f=(f-w["bn0.running_mean"])/np.sqrt(w["bn0.running_var"]+1e-5)*w["bn0.weight"]+w["bn0.bias"]
        for layer in (1,3,5,7):
            f=f@w[f"mlp.{layer}.weight"].T+w[f"mlp.{layer}.bias"]
            if layer<7:
                f=np.maximum(f,0)
        x=f[:,0]
        ctrl=base[idx].astype(np.float32)
        neg=x<=0
        safe=ctrl-np.where(x>=0,np.float32(1e-6),np.float32(-1e-6))
        y=x.copy()
        y[neg]=safe[neg]*np.expm1(np.minimum(x[neg]/safe[neg],88.))
        correction[idx]=y+np.float32(1e-6)
    return correction,[len(v) for v in signed]


def decode(study,budget):
    panel=np.load(WORK/f"{study}-panel.npz")
    decoder=STUDIES[study][0]
    w=load_file(SOURCE/f"{decoder}-model.safetensors")
    index={g:i for i,g in enumerate(panel["genes"])}
    decoded,receipts=[],[]
    rows=prompts(study,WORK,SOURCE)
    if budget==1024:
        rows=rows[:12]
    for key,prompt in rows:
        p=WORK/"generations"/f"{study}-{key}-{budget}.json"
        if not p.exists():
            raise FileNotFoundError(f"Missing a frozen generation for {study}/{key}/{budget}")
        o=json.loads(p.read_text())
        assert o["prompt_sha256"]==digest(prompt) and o["key"]==key
        r,num=expression_corrections(o["text"],index,panel["base"],w)
        assert np.isfinite(r).all()
        decoded.append(r)
        receipts.append({k:o[k] for k in ["key","budget","token_count","stopped","prompt_sha256","token_sha256","revision","backend","dtype"]} |
                        {"prefix_256_sha256":digest(json.dumps(o["tokens"][:256],separators=(",",":"))),
                         "up_mentions":num[0],"down_mentions":num[1],"updated_coordinates":int(np.count_nonzero(r))})
    sparse.save_npz(DATA/f"{study}-decoded-{budget}.npz",sparse.csr_matrix(np.asarray(decoded)))
    pd.DataFrame(receipts).to_csv(DATA/f"{study}-prediction-receipts-{budget}.tsv",sep="\t",index=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("study",choices=["A","B"])
    p.add_argument("--budget",type=int,default=256)
    a=p.parse_args()
    decode(a.study,a.budget)
