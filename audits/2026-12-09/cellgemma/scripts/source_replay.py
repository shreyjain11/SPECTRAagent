"""Re-read the canonical measurements and compare every pooled profile to scoring inputs."""
import argparse
from common import *
from sources import profiles


def verify(study):
    if study=="B" and not (ROOT/"frozen"/"confirmation.json").exists():
        raise RuntimeError("H1 perturbation outcomes are reserved")
    report={}
    for role in ("reference","inputs","outcomes"):
        genes,groups,expression=profiles(study,role=="reference",role,save=False)
        original=np.load(WORK/f"{study}-{role}.npz")
        assert genes.tolist()==original["genes"].tolist() and list(groups)==original["keys"].tolist()
        np.testing.assert_allclose(expression,original["expression"],rtol=1e-10,atol=1e-12)
        report[role]={"groups":len(groups),"native_assay_coordinates":len(genes),
                      "values_compared":int(expression.size),
                      "maximum_absolute_discrepancy":float(np.abs(expression-original["expression"]).max())}
    record(PROV/f"{study}-phenotype-replay.json",{"study":study,"source":"canonical source-file re-extraction",
           "relative_tolerance":1e-10,"absolute_tolerance":1e-12,"groups":report})


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("study",choices=["A","B"])
    verify(cli.parse_args().study)
