"""Check the actual inference environment's response cache against its checkpoint and training manifest."""
import json
import torch
from common import CACHE, SPLIT, read, sha

def validate():
    path=CACHE/"model/k562/best_auprc.ckpt"
    checkpoint=torch.load(path,map_location="cpu",mmap=True,weights_only=False)["pie"]
    stats=checkpoint["data_stats"];train=CACHE/"split"/SPLIT/"train.json"
    assert stats["train_json_sha256"]==sha(train)
    expected={(label.rsplit(".",1)[-1],g) for label,genes in read(train).items() for g in genes}
    cache=CACHE/"evidence_cache/evidence"/stats["evidence_key"]
    actual=[]
    shards=sorted(cache.glob("context_response/*/shard_meta.json"))
    for p in shards:
        m=read(p)
        assert m["dataset"]=="replogle" and m["train_json_sha256"]==sha(train)
        actual.extend(tuple(key) for key in m["donor_keys"])
    assert len(set(actual))==len(actual) and set(actual)==expected
    manifest=read(cache/"response_meta.json")
    assert int(manifest["n_rows_accumulated"])==len(expected) and manifest["cache_key"]==stats["evidence_key"]
    return {"checkpoint_sha256":sha(path),"evidence_key":stats["evidence_key"],"training_split_sha256":sha(train),
       "actual_unique_donors":len(set(actual)),"nontraining_donors":len(set(actual)-expected),
       "missing_training_donors":len(expected-set(actual)),"shards":len(shards),"torch":str(torch.__version__)}
if __name__=="__main__":
    print(json.dumps(validate(),indent=2,sort_keys=True))
