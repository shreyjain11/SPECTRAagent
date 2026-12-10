"""Record file chronology on the original inference host, independently of the scientific outcomes."""
from datetime import datetime,timezone
from common import CACHE,EVIDENCE,prediction_dir,read,save,sha

def collect():
    release=read(EVIDENCE/"release_B.json")
    t=datetime.fromisoformat(release["timestamp_utc"]).timestamp()
    def utc(x):return datetime.fromtimestamp(x,timezone.utc).isoformat()
    batches={}
    for stage in ["A","B"]:
        rows=[]
        for p in sorted(prediction_dir(stage).glob("run-*.json")):
            j=read(p);end=p.stat().st_mtime
            rows.append({"artifact":j["artifact"],"rows":j["rows"],"receipt_written_utc":utc(end),
                "approximate_inference_start_utc":utc(end-j["elapsed_seconds"])})
        assert sum(r["rows"] for r in rows)=={"A":998,"B":1332}[stage]
        batches[stage]=rows
    first=min(r["approximate_inference_start_utc"] for r in batches["B"])
    latest=max(r["receipt_written_utc"] for r in batches["A"])
    labels={}
    for n in ["tested","fdr","lfc_true"]:
        p=CACHE/"B/preprocessed"/(n+".npy")
        assert p.stat().st_mtime>=t
        assert sha(p)==read(CACHE/"B/preprocessed/meta.json")["array_sha256"][p.name]
        labels[n]={"file_last_write_utc":utc(p.stat().st_mtime),"sha256":sha(p)}
    assert datetime.fromisoformat(first).timestamp()>t and datetime.fromisoformat(latest).timestamp()<t
    save(EVIDENCE/"original_host_chronology.json",{"record_type":"time evidence for the original run",
       "release_utc":release["timestamp_utc"],"latest_A_prediction_receipt_utc":latest,
       "earliest_estimated_B_forward_pass_utc":first,"unsealed_axes":release["confirm_axes"],"raw_batches":batches,
       "B_measurements":labels,
       "pre_release_check":"Immediately before the first release, the controller asserted the Orion LFC array and predictions/B directory were absent. The scoring and fetch entry points required the release receipt.",
       "timing_scope":"Start times subtract logged inference duration from receipt modification times. The response file times record local writes during retrieval and do not independently prove absence of earlier viewing. The documented access history and pre-release assertions supply that evidence."})
if __name__=="__main__":collect()
