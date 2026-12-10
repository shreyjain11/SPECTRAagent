"""Repeat original-input validity checks and record the actual execution time of each review action."""
from datetime import datetime,timezone
import subprocess,sys
from common import EVIDENCE, ROOT, save, sha

def now():return datetime.now(timezone.utc).isoformat()
def run():
    tasks=[("verify_split.py","split_audit.json"),("verify_features.py","feature_replay.json"),
        ("input_coverage.py","model_input_audit.json"),("label_equivalence.py","training_label_equivalence.json"),
        ("verify_scores.py","score_replay.json"),("training_overlap.py","overlap_with_training.json")]
    actions=[]
    for script,artifact in tasks:
        began=now()
        subprocess.run([sys.executable,str(ROOT/"scripts"/script)],check=True)
        actions.append({"command":"python scripts/"+script,"start_utc":began,"end_utc":now(),"exit_code":0,
                        "artifact":"evidence/"+artifact,"artifact_sha256":sha(EVIDENCE/artifact)})
    save(EVIDENCE/"finish_execution.json",{"cycle":"After fetching live finish review","actions":actions})
if __name__=="__main__":run()
