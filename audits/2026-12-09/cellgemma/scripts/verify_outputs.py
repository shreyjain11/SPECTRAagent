"""Verify prediction rows, numerical reconstruction and reference scores from runtime evidence."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from safetensors.numpy import load_file
from common import *
from decode import expression_corrections
from model import prompts,REV
from sources import label_metadata
from amplitude import constrained_octiles


def verify(study,runtime=False):
    p=np.load(WORK/f"{study}-panel.npz")
    r=np.load(WORK/f"{study}-reference.npz")
    ids=r["keys"].tolist(); ix={g:i for i,g in enumerate(r["genes"])}
    rx=r["expression"][:,[ix[g] for g in p["genes"]]]
    rd=rx[[not k.startswith("@") for k in ids]]-rx[ids.index("@reference_control")]
    refs=(np.abs(rd)<=.1).mean(0)
    prospective=pd.read_csv(DATA/f"{study}-S-prospective.tsv.gz",sep="\t")
    assert prospective.readout_key.tolist()==list(map(readout_key,p["genes"]))
    np.testing.assert_allclose(prospective.similarity,refs,atol=1e-8)
    np.testing.assert_array_equal(prospective.octile_repair,constrained_octiles(refs))
    np.testing.assert_array_equal(prospective.level,levels(refs,5,.01))
    np.testing.assert_allclose(p["R"],np.abs(np.mean(np.where(np.abs(rd)>=.03,np.sign(rd),0),axis=0)))
    dispersion=np.median(np.abs(rd-np.median(rd,axis=0)),axis=0)
    continuous=pd.read_csv(DATA/f"{study}-M-prospective.tsv.gz",sep="\t")
    assert continuous.readout_key.tolist()==prospective.readout_key.tolist()
    np.testing.assert_allclose(continuous.median_absolute_deviation,dispersion,atol=1e-10)
    for n in (3,5,8):
        np.testing.assert_array_equal(continuous[f"levels_{n}"],levels(-dispersion,n,.0001))
    # Independently bind every outcome aggregate to the actual evaluated source-file rows.
    path,src_ids,symbols,genes=label_metadata(study,False)
    groups=json.loads((PROV/f"{study}-outcomes-sources.json").read_text())["source_groups"]
    lookup={x["group"]:x for x in groups}
    assert set(lookup)=={cond_key(t) for t in p["targets"]}
    for target in p["targets"]:
        actual=src_ids[symbols==target]; row=lookup[cond_key(target)]
        assert len(actual)==row["rows"] and len(actual)>0
        assert digest("\n".join(sorted(actual)))==row["source_ids_sha256"]
    decoder=STUDIES[study][0]
    w=load_file(SOURCE/f"{decoder}-model.safetensors")
    coord={g:i for i,g in enumerate(p["genes"])}
    rec=pd.read_csv(DATA/f"{study}-prediction-receipts-256.tsv",sep="\t",dtype={"key":str})
    assert rec.key.is_unique and set(rec.revision)=={REV}
    assert rec.key.tolist()==[cond_key(t) for t in p["targets"]]
    corr=sparse.load_npz(DATA/f"{study}-decoded-256.npz").tocsr()
    assert corr.shape==(len(rec),len(coord))
    for i,(key,prompt) in enumerate(prompts(study,WORK,SOURCE)):
        assert rec.iloc[i].prompt_sha256==digest(prompt)
        if runtime:
            raw=json.loads((WORK/"generations"/f"{study}-{key}-256.json").read_text())
            assert raw["key"]==key and raw["revision"]==REV
            assert digest(json.dumps(raw["tokens"],separators=(",",":")))==rec.iloc[i].token_sha256
            new,_=expression_corrections(raw["text"],coord,p["base"],w)
            np.testing.assert_allclose(new,corr.getrow(i).toarray()[0],rtol=1e-6,atol=1e-7)
    result={"study":study,"condition_keys_verified":len(rec),"raw_phenotype_row_memberships_verified":sum(v["rows"] for v in groups),
            "all_scored_examples_in_checkpoint_holdout":set(p["targets"])<=set(arc_split("Test")),
            "recomputed_reference_readout_features":len(refs),"recomputed_dispersion_readouts_and_three_resolutions":len(dispersion),
            "prompt_hashes_recomputed":len(rec),
            "output_token_streams_and_decoder_recomputed":len(rec) if runtime else 0,
            "numerical_result":f"data/{study}-decoded-256.npz","numerical_sha256":filehash(DATA/f"{study}-decoded-256.npz"),
            "opaque_per_condition_receipts":f"data/{study}-prediction-receipts-256.tsv","unknown_or_unmatched_output_keys":0}
    if runtime:record(PROV/f"{study}-output-check.json",result)
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("study",choices=["A","B"]);p.add_argument("--runtime",action="store_true")
    a=p.parse_args();print(verify(a.study,a.runtime))
