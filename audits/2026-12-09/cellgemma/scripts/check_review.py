"""Retrieve the live SPECTRA document and compare it with the supplied run copy."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen


ROOT = Path(__file__).resolve().parents[1]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("document", choices=["protocol", "finish"])
    cli.add_argument("--local-copy", type=Path, required=True)
    cli.add_argument("--cache", type=Path, required=True)
    args = cli.parse_args()
    url = f"https://spectra.yashaektefaie.com/{args.document}.md"
    with urlopen(url, timeout=60) as response:
        live = response.read()
        status = response.status
    provided = args.local_copy.read_bytes()
    args.cache.mkdir(parents=True, exist_ok=True)
    (args.cache / f"live-{args.document}.md").write_bytes(live)
    ledger = ROOT / "provenance/review-sources.json"
    entries = json.loads(ledger.read_text()) if ledger.is_file() else {}
    entries[args.document] = {"url": url, "retrieved_utc": datetime.now(timezone.utc).isoformat(),
                              "http_status": status, "bytes": len(live),
                              "sha256": hashlib.sha256(live).hexdigest(),
                              "provided_copy_sha256": hashlib.sha256(provided).hexdigest(),
                              "byte_identical_to_provided_copy": live == provided}
    ledger.write_text(json.dumps(entries, indent=2) + "\n")
    print(json.dumps(entries[args.document]))
