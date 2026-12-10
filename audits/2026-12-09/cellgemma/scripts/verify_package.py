"""Verify the redistributable files, confirmation freeze and saved notebook outputs."""
import csv
import hashlib
import json
from pathlib import Path


ROOT=Path(__file__).resolve().parents[1]


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def verify():
    with (ROOT/"downloads.tsv").open() as f:
        items=list(csv.DictReader(f,delimiter="\t"))
    names={r["path"] for r in items}
    assert len(names)==len(items)
    evidence_dirs = ("data","figures","frozen","notebooks","provenance","results","scripts")
    actual = {p.name for p in ROOT.iterdir() if p.is_file() and not p.name.startswith(".") and p.name != "downloads.tsv"}
    for directory in evidence_dirs:
        actual.update(str(p.relative_to(ROOT)) for p in (ROOT/directory).rglob("*") if p.is_file()
                      and "__pycache__" not in p.parts and not any(x.startswith(".") for x in p.relative_to(ROOT).parts))
    assert actual == names,actual.symmetric_difference(names)
    for row in items:
        path=(ROOT/row["path"]).resolve()
        assert path.is_relative_to(ROOT) and path.stat().st_size==int(row["bytes"])
        assert sha(path)==row["sha256"],row["path"]
    notice=json.loads((ROOT/"frozen/confirmation.json").read_text())
    for name,checksum in notice["sha256"].items():
        assert sha(ROOT/name)==checksum,name
    assert notice["B_perturbed_outcome_access_at_freeze"] is False
    assert notice["confirmatory_candidates"]
    notebooks = sorted((ROOT/"notebooks").glob("*.ipynb"))
    assert [p.name for p in notebooks] == ["01_source_and_panels.ipynb","02_accuracy.ipynb"]
    for path in notebooks:
        nb=json.loads(path.read_text())
        codes=[c for c in nb["cells"] if c["cell_type"]=="code"]
        assert [c["execution_count"] for c in codes]==list(range(1,len(codes)+1))
        outputs=[o for c in codes for o in c.get("outputs",[])]
        assert all(o["output_type"]!="error" for o in outputs)
        assert any("image/png" in o.get("data",{}) for o in outputs)
    for s in ("A","B"):
        v=json.loads((ROOT/"provenance"/f"{s}-output-check.json").read_text())
        assert v["output_token_streams_and_decoder_recomputed"]==v["condition_keys_verified"]
        assert sha(ROOT/v["numerical_result"])==v["numerical_sha256"]
        token_file = ROOT/"provenance"/f"{s}-token-check.json"
        checks = json.loads(token_file.read_text())["checks"]
        assert [c["budget"] for c in checks] == [256,1024]
        assert all(c["text_or_hash_mismatches"]==0 for c in checks)
        for size in ((256,1024,8192) if s=="A" else (256,1024)):
            with (ROOT/"data"/f"{s}-prediction-receipts-{size}.tsv").open() as f:
                rows=list(csv.DictReader(f,delimiter="\t"))
            assert len(rows)==(v["condition_keys_verified"] if size==256 else 12)
            assert len({r["key"] for r in rows})==len(rows)
    figures=sorted((ROOT/"figures").glob("*.svg"))
    assert {p.stem for p in figures} == {"absolute-accuracy","profile-accuracy","five-axes","continuous-error","A-axis-curves","B-axis-curves"}
    assert all(path.with_suffix(".png").is_file() for path in figures)
    extra = json.loads((ROOT/"provenance/A-publisher-token-check.json").read_text())["checks"]
    assert len(extra)==1 and extra[0]["budget"]==8192 and extra[0]["conditions"]==12 and extra[0]["text_or_hash_mismatches"]==0
    delivery=ROOT/"provenance/redistribution-check.json"
    if delivery.is_file():
        from check_redistribution import payload
        replay=json.loads(delivery.read_text())
        assert payload(ROOT)==replay["scientific_payload_sha256"]
        assert len(replay["byte_identical_regenerated_figures"])==12 and not replay["source_inputs_needed"]
    print(f"Verified {len(items)} manifest entries, {len(notice['sha256'])} frozen inputs, {len(notebooks)} executed notebooks and {len(figures)} figure pairs.")


if __name__=="__main__":
    verify()
