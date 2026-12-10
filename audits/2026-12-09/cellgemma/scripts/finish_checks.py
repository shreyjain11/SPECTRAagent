"""Execute the post-review source, split, numerical, and independence checks."""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
LOG = ROOT / "provenance/finish-execution.json"


def utc():
    return datetime.now(timezone.utc).isoformat()


if __name__ == "__main__":
    evidence = json.loads((ROOT/"provenance/review-sources.json").read_text())
    assert evidence["finish"]["byte_identical_to_provided_copy"]
    cycle = {"phase":"After retrieval and reading of the live finish review",
             "live_finish_sha256":evidence["finish"]["sha256"],"start_utc":utc(),"commands":[]}
    history = json.loads(LOG.read_text()) if LOG.exists() else []
    history.append(cycle)
    def save():
        LOG.write_text(json.dumps(history,indent=2)+"\n")
    save()
    commands = [["validate_split.py"],["check_collections.py"],["check_features.py"]]
    for s in ("A","B"):
        commands.extend([["source_replay.py",s],["verify_outputs.py",s,"--runtime"]])
    commands.extend([["summarize.py","both"],["review_evidence.py"],["ledger.py"]])
    for script,*args in commands:
        event = {"command":" ".join(["python","scripts/"+script,*args]),"start_utc":utc()}
        cycle["commands"].append(event)
        process = subprocess.run([sys.executable,str(ROOT/"scripts"/script),*args])
        event.update(end_utc=utc(),returncode=process.returncode)
        save()
        process.check_returncode()
    freeze = json.loads((ROOT/"frozen/confirmation.json").read_text())
    for name, sha in freeze["sha256"].items():
        with (ROOT/name).open("rb") as f:
            assert hashlib.file_digest(f,"sha256").hexdigest()==sha,name
    cycle.update(end_utc=utc(),confirmation_inputs_verified=len(freeze["sha256"]),
                 result="Completed source and numerical replays on both finite panels; confirmation freeze preserved.")
    save()
