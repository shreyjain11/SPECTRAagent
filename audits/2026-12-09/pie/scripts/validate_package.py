"""Check the portable numerical package without model weights or outside services."""
import re
import struct
from xml.etree import ElementTree
import nbformat
import numpy as np
import pandas as pd
from common import ROOT, EVIDENCE, SPECS, RESULTS, read, sha

def validate():
    release = read(EVIDENCE / "release_B.json")
    for path, frozen in read(SPECS / "freeze_receipt.json").items():
        assert sha(ROOT / path) == frozen["sha256"], path
    for path, digest in release["frozen_artifact_sha256"].items():
        assert sha(ROOT / path) == digest, path
    tests = {k:v for s in "AB" for k,v in read(RESULTS / f"tests_{s}.json").items()}
    panel = pd.read_csv(EVIDENCE / "prospective_panel.csv.gz")
    levels = pd.read_csv(EVIDENCE / "panel_levels.csv.gz")
    assert panel.profile.is_unique
    assert set(panel[panel.study=="A"].cluster).isdisjoint(panel[panel.study=="B"].cluster)
    for study in "AB":
        scored = pd.read_csv(RESULTS / f"profiles_{study}.csv.gz")
        planned = panel[panel.study==study]
        assert scored.profile.is_unique and set(scored.profile)==set(planned.profile)
        witnesses = pd.read_csv(RESULTS / f"coordinate_check_{study}.csv.gz")
        assert set(witnesses.profile)==set(scored.profile) and (witnesses.groupby("profile").size()==4).all()
        assert witnesses.measured_lfc_rank_fraction.between(0,1).all()
        assert witnesses.pie_p_de.between(0,1).all() and np.isfinite(witnesses.pie_lfc).all()
        for (axis,view), selection in levels[levels.study==study].groupby(["axis","view"]):
            d = selection.merge(scored, on=["study","profile","cluster","context"], validate="one_to_one")
            out = tests[f"{study}_{axis}_{view}"]
            diff = d[d.five>=4].groupby("context").pie.mean().mean() - d[d.five<=2].groupby("context").pie.mean().mean()
            assert abs(diff-out["endpoints"]["pie"]["contrast"])<1e-8 and len(d)==out["n"]
            if out["supported"]:
                assert out["eligible_for_decision"] and all(out["checks"].values())
                if study=="B":
                    assert release["frozen_views"][axis]==f"B_{axis}_{view}" and tests[f"A_{axis}_full"]["supported"]
    for item in read(EVIDENCE / "table_inventory.json"):
        path = ROOT / item["file"]
        assert sha(path)==item["sha256"] and path.stat().st_size==item["bytes"]
        assert len(pd.read_csv(path))==item["rows"]
    for name in ["training-agreement","axis-contrasts","de-target-definition"]:
        svg = ROOT / "figures" / (name + ".svg")
        png = svg.with_suffix(".png")
        assert ElementTree.parse(svg).getroot().tag.endswith("svg")
        with png.open("rb") as image:
            header=image.read(24)
        assert header[:8]==b"\x89PNG\r\n\x1a\n" and min(struct.unpack(">II",header[16:24]))>=400
    for file in sorted((ROOT/"notebooks").glob("*.ipynb")):
        book=nbformat.read(file,as_version=4);nbformat.validate(book)
        cells=[c for c in book.cells if c.cell_type=="code"]
        assert all(isinstance(c.execution_count,int) for c in cells)
        assert not any(o.output_type=="error" for c in cells for o in c.outputs)
        assert any("image/png" in o.get("data",{}) for c in cells for o in c.outputs)
    for md in ROOT.rglob("*.md"):
        for dest in re.findall(r"\[[^\]]+\]\(([^)]+)\)",md.read_text()):
            if dest.startswith(("http://","https://","#","mailto:")):continue
            assert (md.parent / dest.split("#")[0]).exists(), (md.name,dest)
    print(f"Verified {len(tests)} test records, {len(panel)} planned and scored profiles, frozen file hashes, tabular checksums, figures, notebooks and document links.")
if __name__=="__main__":
    validate()
