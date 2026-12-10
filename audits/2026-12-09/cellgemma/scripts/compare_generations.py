"""Verify an independently re-executed batch against the original raw token streams."""
import argparse
import csv
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("study", choices=["A","B"])
    cli.add_argument("--original", type=Path, required=True)
    cli.add_argument("--repeat", type=Path, required=True)
    args = cli.parse_args()
    with (ROOT/"data"/f"{args.study}-prediction-receipts-256.tsv").open() as stream:
        receipt = {r["key"]:r for r in csv.DictReader(stream,delimiter="\t")}
    output = []
    for path in sorted(args.repeat.glob(f"{args.study}-*-256.json")):
        repeated = json.loads(path.read_text())
        original = json.loads((args.original/path.name).read_text())
        key = original["key"]
        assert original["tokens"] == repeated["tokens"]
        stream_hash = hashlib.sha256(json.dumps(repeated["tokens"],separators=(",",":")).encode()).hexdigest()
        assert stream_hash == receipt[key]["token_sha256"]
        for field in ("revision","key","study","budget","token_count","stopped","text","prompt_sha256","token_sha256","batch"):
            assert original[field] == repeated[field], (field,key)
        output.append({"condition_key":key,"token_sha256":stream_hash,"tokens":len(repeated["tokens"]),
                       "batch_size":repeated["batch"]})
    assert output
    result = {"study":args.study,"scope":"Exact full-checkpoint repeat of primary batches already present when the controller checked their offsets",
              "identical_token_streams":len(output),"conditions":output}
    (ROOT/"provenance"/f"{args.study}-primary-cache-replay.json").write_text(json.dumps(result,indent=2)+"\n")
    print(f"{len(output)} repeat generations matched token for token.")
