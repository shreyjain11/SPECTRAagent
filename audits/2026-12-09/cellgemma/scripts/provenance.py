"""Record public source and local artifact identities without infrastructure details."""
from common import *
from download import HF, MODEL
from retrieve import SMALL


def main():
    assets=[]
    for p in sorted(SOURCE.glob("*")):
        name=p.name
        if name not in {**SMALL,**{n:"" for n in ["arc-train.h5ad","arc-test.h5ad","k562-bulk.h5ad","k562-ref.h5ad"]}}:
            continue
        url=SMALL.get(name)
        if not url:
            from download import OBJECT
            url=next(v[1] for v in OBJECT.values() if v[0]==name)
        if name=="model-tree.json":
            # API JSON serialization differences do not change pinned LFS objects.
            role="pinned model-file inventory"
        elif name.endswith(".h5ad"):role="measurements and record identifiers"
        elif "counts_" in name:role="checkpoint-anchored split manifest; only target_gene used"
        elif name=="kg.json":role="model-supplied descriptor and externally inspectable graph"
        else:role="model, split or processing documentation" if name.endswith((".pdf",".md")) else "publisher parameters or metadata"
        assets.append({"cache_name":name,"url":url,"bytes":p.stat().st_size,"sha256":filehash(p),"role":role})
    idx=json.loads((SOURCE/"model-tree.json").read_text())
    weights=[{"path":s["path"],"url":HF+s["path"],"bytes":s["size"],"sha256":s["lfs"]["oid"]}
             for s in idx if s["path"].startswith("model-000")]
    record(PROV/"provenance.json",{"model":"google/cellgemma-e4b","revision":MODEL,"weights":weights,
        "source_files":assets,"inference_reference":f"https://huggingface.co/google/cellgemma-e4b/blob/{MODEL}/README.md",
        "model_page":"https://deepmind.google/models/gemma/cellgemma/",
        "Arc_docs":"https://github.com/ArcInstitute/arc-virtual-cell-atlas/blob/fae0c04a95ce2e175d6ab6301535136377cb1629/virtual-cell-challenge/README.md",
        "figshare":"https://doi.org/10.6084/m9.figshare.20029387.v1",
        "original_K562_study":"https://doi.org/10.1016/j.cell.2022.05.013",
        "access":{"model":"Apache-2.0; weights and decoder files retrieved by immutable commit, omitted here",
                  "Replogle":"CC BY 4.0, Replogle et al.; external retrieval",
                  "Arc":"CC0 1.0 per Arc Virtual Cell Atlas; external retrieval"},
        "known_gaps":["Entire internal fine-tuning manifest and private QC loader are unavailable.",
            "Membership of the external day-6 calibration measurements in supervised fine-tuning is unknown.",
            "CellGemma pretraining contains broad single-cell and text corpora; no universal pretraining-absence claim.",
            "Scope is fixed measured readouts and two historical screens; target identities partly recur."],
        "retrieval":"python scripts/retrieve.py --source <source-cache> --weights <weights-cache>",
        "raw_logs":"private, outside this package"})
if __name__=="__main__":main()
