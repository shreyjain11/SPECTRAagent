"""Normalize public provenance and prediction receipts. Account paths and URLs with credentials are excluded."""
import importlib.metadata as packages
import platform
import pandas as pd
from common import *

def collect():
    inputs=[]
    for p in sorted((CACHE/"receipts").rglob("*.json")):
        r=read(p); inputs.append({**r,"cache_path":"$PIE_AUDIT_CACHE/"+r["repo"]+"/"+r["path"]})
    releases={s:{"repository":"https://huggingface.co/"+name,"revision":rev} for s,(name,rev) in PINS.items()}
    batches=[]
    for stage in ["calibration","A","B"]:
        directory=prediction_dir(stage)
        for jp in sorted(directory.glob("run-*.json")):
            j=read(jp);path=directory/j["artifact"]
            assert sha(path)==j["sha256"]
            batches.append({**j,"cache_path":"$PIE_AUDIT_PREDICTIONS/"+stage+"/"+j["artifact"],"bytes":path.stat().st_size})
    version={pkg:packages.version(pkg) for pkg in ["numpy","scipy","pandas","pyarrow","matplotlib","scikit-learn","torch","nbformat","ipython","requests","PyYAML"]}
    save(EVIDENCE/"provenance.json",{"model_code":"https://github.com/ArcInstitute/pie/tree/"+CODE,"release_repositories":releases,
        "model_paper":"https://doi.org/10.64898/2026.10.02.756297","model_landing_page":"https://arcinstitute.org/tools/pie",
        "experiment":"replogle_wdataset/k562, best_auprc; one fixed checkpoint for both studies",
        "acquisition_command":"See README; python scripts/fetch.py STAGE and python scripts/text_subset.py STUDY. All ordinary files verified against immutable Hub LFS SHA-256 or Git blob SHA-1. Ranged token rows are pinned by revision, validated offsets, per-row SHA-256 and subset digest.",
        "checkpoint_training_manifest":"evidence/split_audit.json","inputs":inputs,
        "input_roles":{"A":"K562 development outcomes; other contexts furnish only exact training rows. Unperturbed Replogle controls support basal features and queries.",
            "B":"Independent Orion experiment. Before the release gate only identifiers, vocabulary and unperturbed controls entered the audit.",
            "source":"Unmodified public model inputs. STRING features form the prospective network proxy. NCBI text tokens are retrieved by byte offset, preserving official key/alias resolution.",
            "split":"Canonical train/val and both held-out K562 lists, reconciled against exact checkpoint.",
            "model":"Weights, embedded and adjacent config/statistics; author-provided native-axis row metrics are used for calibration and the separately labelled native-AP analysis."},
        "measurement_lineage":["https://doi.org/10.1016/j.cell.2022.05.013","https://doi.org/10.25452/figshare.plus.20029387.v1",
            "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE264667","https://doi.org/10.1101/2025.06.11.659105",
            "https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Orion"],
        "semantic_roles":"The readout unit is a measured gene inside a context–perturbation profile. Perturbation identity is the cluster. Official fold assignments, control expression, network embeddings and training-only response profiles determine the axes. No cell is treated as an independent accuracy replicate.",
        "prediction_source":"Fresh inference for the calibrated, common-axis analysis. Control-only query dirs, original model and readout, no fitting. Raw prediction caches are local. Four fixed witness coordinates/profile and all profile scores are included.",
        "prediction_batches":batches,"analysis_environment":{"python":platform.python_version(),"packages":version},
        "model_license":url("model","MODEL_LICENSE.md"),"model_acceptable_use":url("model","MODEL_ACCEPTABLE_USE_POLICY.md"),
        "reproducibility_limits":["Raw original cell barcodes were not reprocessed. Released fixed pseudobulk measurements and published experimental lineage bind the analysis.",
        "Public compendium and upstream assay licenses are distinct. No raw third-party matrices, KB vectors or weights are redistributed.",
        "Floating-point details differ between PyTorch builds. Native-author calibration and recorded prediction-file hashes document the measured run.",
        "The controller owns external hosting. Bundle-relative paths identify the per-profile score files pending any public URL."]})
    inventory=[]
    for p in sorted(RESULTS.glob("*")):
        if p.suffix in [".csv",".gz"]:
            rows=len(pd.read_csv(p))
            inventory.append({"file":str(p.relative_to(ROOT)),"bytes":p.stat().st_size,"rows":rows,"sha256":sha(p)})
    save(EVIDENCE/"table_inventory.json",inventory)
if __name__=="__main__":collect()
