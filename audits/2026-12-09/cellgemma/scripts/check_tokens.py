"""Bind every saved model response to the pinned tokenizer and generation receipts."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path

from transformers import AutoTokenizer


ROOT = Path(__file__).resolve().parents[1]


def verify(study, work, weights, publisher_only=False):
    checkpoint = json.loads((ROOT / "provenance/full-checkpoint.json").read_text())
    for name in ("tokenizer.json", "tokenizer_config.json", "generation_config.json"):
        with (weights / name).open("rb") as stream:
            assert hashlib.file_digest(stream, "sha256").hexdigest() == checkpoint["files"][name]["sha256"]
    tok = AutoTokenizer.from_pretrained(weights, local_files_only=True)
    stop_ids = {tok.eos_token_id, tok.convert_tokens_to_ids("<turn|>")}
    config = json.loads((weights / "generation_config.json").read_text())
    checks = []
    for limit in ((8192,) if publisher_only else (256, 1024)):
        path = ROOT / "data" / f"{study}-prediction-receipts-{limit}.tsv"
        with path.open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        count = 0
        early = 0
        for row in rows:
            obj = json.loads((work / "generations" / f"{study}-{row['key']}-{limit}.json").read_text())
            seq = obj["tokens"]
            assert obj["revision"] == row["revision"] == checkpoint["commit"]
            assert obj["study"] == study and obj["key"] == row["key"] and obj["budget"] == limit
            assert len(seq) == obj["token_count"] == int(row["token_count"])
            assert 0 < len(seq) <= limit and not any(token in stop_ids for token in seq[:-1])
            assert (seq[-1] in stop_ids) == obj["stopped"]
            assert obj["stopped"] or len(seq) == limit
            assert tok.decode(seq, skip_special_tokens=True).strip() == obj["text"]
            code = json.dumps(seq, separators=(",", ":")).encode()
            assert hashlib.sha256(code).hexdigest() == obj["token_sha256"] == row["token_sha256"]
            count += len(seq)
            early += int(obj["stopped"])
        expected = (97 if study == "A" else 100) if limit == 256 else 12
        assert len(rows) == expected
        checks.append({"budget": limit, "conditions": len(rows), "decoded_tokens": count,
                       "valid_end_markers": early, "text_or_hash_mismatches": 0})
    return {"study": study, "revision": checkpoint["commit"], "config_top_k": config["top_k"],
            "config_top_p": config["top_p"], "checks": checks}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", choices=["A", "B"])
    parser.add_argument("--publisher-only", action="store_true")
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--work", type=Path, default=Path(os.environ.get("AUDIT_WORK", ROOT.parent / ".local/work")))
    args = parser.parse_args()
    if args.publisher_only and args.study != "A":
        parser.error("The publisher-budget development sample is K562 only")
    result = verify(args.study, args.work, args.weights, args.publisher_only)
    label = "publisher-token" if args.publisher_only else "token"
    (ROOT / "provenance" / f"{args.study}-{label}-check.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result)
