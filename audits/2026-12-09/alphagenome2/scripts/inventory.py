"""Record byte lengths, source digests and retrieval roles used in this audit."""

from common import CACHE, E, SOURCES, sha, dump, get

ROLES = {
    "scores_rna.pkl": (
        "target_model_outputs",
        "External benchmark producers archived actual AG2 API predictions; calibrated log2 panel CPM and measured development pseudobulks. Use ref-FOLD_1 only.",
    ),
    "genes.pkl": ("row_identity", "Published fold3 ordered candidate gene records"),
    "val_genes.tsv": (
        "row_identity",
        "Scooby fold4 candidate gene names in source order",
    ),
    "attrs32.gz": (
        "row_identity",
        "UCSC GENCODE v32 official table, gene IDs and measurement-era names",
    ),
    "ag_regions.bed.gz": (
        "checkpoint_split",
        "GRCh38 training interval manifest pinned by released client and paper",
    ),
    "pbref.gz": (
        "row_identity",
        "Cell-agnostic NeurIPS reference used to reconstruct anonymous row keys. Its values never define similarity or baseline.",
    ),
    "gencode.feather": (
        "external_annotation",
        "Official v46 gene bodies and IDs; zero-based half-open coordinates",
    ),
    "cl.obo": (
        "prospective_feature",
        "Cell Ontology is_a edges with both endpoints in CL",
    ),
    "gtex.gct.gz": (
        "external_baseline",
        "GTEx v8 median TPM in whole blood, identical forecast for all marrow reference choices",
    ),
    "femur.h5ad": (
        "independent_outcomes",
        "Version-pinned CELLxGENE GSE308956 processed raw counts; normal primary femoral head cells only",
    ),
    "variants.parquet": (
        "target_model_outputs",
        "Noncommercial reference-condition v2 signed scores. Evaluation uses all eligible colon natural SNVs.",
    ),
    "eqtl_catalogue.tsv": (
        "measurement_metadata",
        "eQTL Catalogue r8 sample and study map",
    ),
    "ag2.pdf": (
        "model_and_authors_results",
        "Gayoso et al. bioRxiv preprint, release November 2026, authoritative methods and model configurations",
    ),
}


def main():
    out = {}
    for name, url in SOURCES.items():
        p = get(name) if not (CACHE / name).exists() else CACHE / name
        role, desc = ROLES.get(
            name,
            (
                "code_or_source_metadata",
                "Pinned source code, release metadata or accession evidence for output binding, reference inputs or dataset lineage.",
            ),
        )
        out[name] = dict(
            url=url,
            sha256=sha(p),
            bytes=p.stat().st_size,
            cache=name,
            role=role,
            use=desc,
        )
    idx = CACHE / "qtl.tbi"
    from variants import URL

    out["qtl.tbi"] = dict(
        url=URL + ".tbi",
        sha256=sha(idx),
        bytes=idx.stat().st_size,
        cache="qtl.tbi",
        role="measurement_index",
        use="Select published GTEx position ranges by genomic coordinates only",
    )
    dump(E / "input_manifest.json", out)
    prov = dict(
        model={
            "name": "Google DeepMind AlphaGenome 2",
            "paper": "https://doi.org/10.64898/2026.11.11.765857",
            "client": "https://github.com/google-deepmind/alphagenome",
            "client_release": "https://github.com/google-deepmind/alphagenome/tree/f7b58d65f1dca93f9050086908b505a3304945fb",
            "source_doc_revision": "7ab2cb17cf3af6b1db7fe690ca233bb5461808a7",
            "weights_executed_here": False,
            "new_server_inference": False,
            "weight_digest": None,
        },
        expression={
            "code_and_scored_output_revision": "12b4ebb09584fb68f21821a8078b590fba14ce5b",
            "model_binding": "Prediction call passes the v2 enum explicitly. Output arm directory is constructed from that same enum. The publication packer reads the ref-FOLD_1 arm for each fold. The saved cell-type map is derived from FOLD_1 supported_conditions. Cross-check with the 2.0.0 release wheel.",
            "fold_binding": "Six training partitions, fold3 validation, fold4 test. Exclude gene-body overlap with all expanded training windows and require TSS in a central evaluation interval. Input sequence flank novelty beyond each assessed gene is unclaimed.",
            "A_phenotype": "GSE194122, normal primary marrow; separate study used as reference during model training, genome held out as specified. See evidence/source_recheck.json.",
            "B_phenotype": "GSE308956 (Aguilar-Navarro et al.), independent normal subjects from elective hip replacement; original study has CHIP and non-CHIP subjects. Study first public Aug 13 2026, collection published Sep 30 2026. Only publicly deidentified normal cell subset enters.",
            "B_access": "https://cellxgene.cziscience.com/collections/2317da21-e990-4002-85e2-b75f94f78403",
            "donor_membership": "Source study procurement, accession inventory, sample namespaces, measurement protocols and genomic overlap audited; cross-project personal identifiers unavailable.",
            "authors_baseline": "Published benchmark uses a cell-blind BMMC vector for other analyses. This audit uses that vector for anonymous ID linkage only.",
        },
        variants={
            "source": "https://github.com/wzp24k/IBD-AlphaGenome2-Macrophage-Prioritization/tree/ac460fc8686dacd08c4dc10eec681f8a6de35cb8",
            "model_binding": "The released script uses the v2 client with its all-folds default. Absolute service revision and resolved runtime configuration beyond the released call are unavailable. This panel is exploratory.",
            "label_source": URL,
            "study_id": "QTS000015",
            "dataset_id": "QTD000231",
            "donor_n": 477,
            "retrieval": "scripts/variants.py retrieve; exact BGZF byte ranges, file checksums and per-range sizes in evidence/variant_range_checks.json",
            "allele_convention": "https://github.com/eQTL-Catalogue/eQTL-Catalogue-resources/blob/cbbe51885ad00b7d3f77f3da480c2e6493c47d1b/tabix/Columns.md",
            "B": "CEDAR QTS000007 QTD000068, 286 donors. Reserved outcome unopened.",
            "unit": "one GRCh38 chromosome/position/REF/ALT, Ensembl gene, transverse-colon measurement",
            "ascertainment": "Independent scoring release of IBD credible-set variants. Source positive controls and non-SNV keys excluded. All eligible observed cell tracks are pooled irrespective of score magnitude.",
        },
        retrieval={
            "cache": "SPECTRA_CACHE (defaults to a private sibling .local/cache)",
            "full_command": "python scripts/reproduce.py full",
            "compact_command": "python scripts/reproduce.py compact",
            "numerical_artifacts": "results/",
            "source_audit": "evidence/split_audit.json",
            "confirmation_plan": "specs/replication_plan.md",
            "independent_recheck": "evidence/source_recheck.json",
            "fresh_outcome_record": "evidence/exposure.jsonl",
        },
        access={
            "AG2": "https://deepmind.google.com/science/alphagenome/terms",
            "GTEx": "https://gtexportal.org/home/documentationPage",
            "cellxgene": "https://cellxgene.cziscience.com/collections/2317da21-e990-4002-85e2-b75f94f78403",
            "public_package": "Source pointers, eligibility, aggregate metrics, per-comparison correlations and per-pair correctness credits. Raw third-party score caches, UMI matrices and original genotype-based summaries are retrieved from their providers. The BMMC producer licenses its code as MIT and reserves the underlying data terms. Cite the data owners.",
        },
    )
    dump(E / "provenance.json", prov)


if __name__ == "__main__":
    main()
