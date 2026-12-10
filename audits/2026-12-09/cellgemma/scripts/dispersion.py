"""Test continuous absolute error against the dispersion of historical calibration responses."""
import argparse

from common import *
from score import load_data, mean_rows


def interval(values):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if not len(values):
        return [None, None]
    indices = np.random.default_rng(3921).integers(len(values), size=(12000, len(values)))
    return np.quantile(values[indices].mean(axis=1), [.05/16, 1-.05/16]).tolist()


def assignments(study):
    p = np.load(WORK/f"{study}-panel.npz")
    ref = np.load(WORK/f"{study}-reference.npz")
    keys = ref["keys"].tolist()
    ix = {g:i for i,g in enumerate(ref["genes"])}
    g = [ix[s] for s in p["genes"]]
    delta = ref["expression"][:, g] - ref["expression"][keys.index("@reference_control"), g]
    delta = delta[[not k.startswith("@") for k in keys]]
    dispersion = np.median(np.abs(delta - np.median(delta, axis=0)), axis=0)
    return p, dispersion, {n:levels(-dispersion,n,.0001) for n in [3,5,8]}


def panel(study):
    p, mad, bins = assignments(study)
    dist = []
    for j in range(1,6):
        d = mad[bins[5] == j]
        dist.append({"level":j,"units":len(d),"median_MAD":float(np.median(d)) if len(d) else None,
                     "min_MAD":float(d.min()) if len(d) else None,"max_MAD":float(d.max()) if len(d) else None})
    values, counts = np.unique(np.rint(mad/.0001),return_counts=True)
    sizes = {str(n):np.bincount(bins[n],minlength=n+1)[1:].tolist() for n in bins}
    count = len(p["targets"])
    width = 2.735*.060/np.sqrt(count)
    complete = all(min(v)>0 for v in sizes.values())
    ordered = bool(min(sizes["5"])>0 and np.all(np.diff([x["median_MAD"] for x in dist])<0))
    gate = {"study":study,"conditions":count,"distinct_values":len(values),"tied_readouts":int(counts[counts>1].sum()),
            "levels":dist,"counts_per_resolution":sizes,"planned_half_width":float(width),
            "passed":bool(complete and ordered and min(sizes["5"])>=100 and count>=75 and len(values)>=10 and width<=.020)}
    record(PROV/f"{study}-M-panel.json",gate)
    table = {"readout_key":list(map(readout_key,p["genes"])), "median_absolute_deviation":mad, **{f"levels_{n}":v for n,v in bins.items()}}
    pd.DataFrame(table).to_csv(DATA/f"{study}-M-prospective.tsv.gz",sep="\t",index=False,
                               float_format="%.12g",compression={"method":"gzip","mtime":0})
    return gate


def score(study, baseline):
    if study=="B" and not (ROOT/"frozen"/"confirmation.json").is_file():
        raise RuntimeError("Independent outcomes remain sealed")
    p, y, predictions = load_data(study,baseline)
    frozen = pd.read_csv(DATA/f"{study}-M-prospective.tsv.gz",sep="\t")
    gate = json.loads((PROV/f"{study}-M-panel.json").read_text())
    direct = p["targets"][:,None] == p["genes"][None,:]
    exp = rank01(p["control"])
    strata = 10*levels(exp,5,.001) + levels(rank01(p["variability"]),3,.001)
    codes = list(map(cond_key,p["targets"]))
    placebo = np.load(WORK/f"{study}-placebo.npz")["shifts"]
    records = []
    for n in (3,5,8):
        lev = frozen[f"levels_{n}"].to_numpy()
        shared = [b for b in np.unique(strata) if all(np.sum((lev==j)&(strata==b))>=5 for j in [1,n])]
        for name, pred in predictions.items():
            error = np.where(direct,np.nan,np.abs(y-pred))
            cap = np.nanquantile(error,.99,axis=1)[:,None]
            for j in range(1,n+1):
                inside = lev==j
                if not inside.any():
                    continue
                e = error[:,inside]
                items = {"primary":mean_rows(e)}
                if name=="CellGemma" and n==5:
                    items["high expression"] = mean_rows(e[:,exp[inside]>=.5])
                    items["winsorized errors"] = mean_rows(np.minimum(e,cap))
                    strata_means = [mean_rows(e[:,strata[inside]==b]) for b in shared if np.any(strata[inside]==b)]
                    items["expression and noise matched"] = np.mean(strata_means,axis=0) if strata_means else np.full(len(y),np.nan)
                for diagnostic, vals in items.items():
                    records.extend((study,n,j,name,diagnostic,t,v,int(inside.sum())) for t,v in zip(codes,vals))
        if n==5:
            for j in range(1,n+1):
                use = lev==j
                if use.any():
                    vals = np.abs(placebo[:,use]).mean(1)
                    records.extend((study,n,j,"Untreated placebo","primary",f"placebo-{i+1:03d}",v,int(use.sum())) for i,v in enumerate(vals))
    tab = pd.DataFrame(records,columns=["study","n_levels","level","method","analysis","unit_key","value","readouts"])
    dest = WORK if baseline else DATA
    tab.to_csv(dest/f"{study}-M-scores.tsv.gz",sep="\t",index=False,float_format="%.10g",compression={"method":"gzip","mtime":0})
    curves = []
    for keys,g in tab.groupby(["study","n_levels","level","method","analysis"]):
        vals = g.value.dropna().to_numpy()
        lo,hi = interval(vals)
        curves.append((*keys,float(vals.mean()) if len(vals) else None,lo,hi,len(vals),int(g.readouts.iloc[0])))
    curve = pd.DataFrame(curves,columns=["study","n_levels","level","method","analysis","mean","lower","upper","n","readouts"])
    curve.to_csv(dest/f"{study}-M-curves.tsv",sep="\t",index=False,float_format="%.10g")
    if baseline:
        return
    def contrast(n=5,method="CellGemma",diag="primary"):
        g = tab[(tab.n_levels==n)&(tab.method==method)&(tab.analysis==diag)].pivot(index="unit_key",columns="level",values="value")
        return g[1]-g[n] if 1 in g and n in g else pd.Series(dtype=float)
    def val(s):
        return float(s.mean()) if s.notna().any() else None
    primary = contrast()
    effect = val(primary)
    lo,hi = interval(primary)
    details = {k:val(contrast(diag=k)) for k in ("high expression","winsorized errors","expression and noise matched")}
    details.update({f"{n} levels":val(contrast(n)) for n in (3,8)})
    for b in [0,1]:
        details[f"hash half {b}"] = val(primary[[int(k[:8],16)%2==b for k in primary.index]])
    placebo_gap = val(contrast(method="Untreated placebo"))
    points = curve[(curve.n_levels==5)&(curve.method=="CellGemma")&(curve.analysis=="primary")].sort_values("level")["mean"].to_numpy()
    good = {"prospective_panel":gate["passed"],"meaningful":effect is not None and effect>=.030,
            "positive_interval":lo is not None and lo>0,"precision":hi is not None and (hi-lo)/2<=.020,
            "slope":len(points)==5 and np.polyfit(np.arange(5),points,1)[0]<0,
            "adjacent":len(points)==5 and np.max(np.diff(points))<=.010,
            "above_placebo":effect is not None and placebo_gap is not None and effect-placebo_gap>.010}
    good.update({k:v is not None and (v>=.015 if k=="expression and noise matched" else v>0) for k,v in details.items()})
    result = {"study":study,"axis":"M","difference":effect,"interval":[lo,hi],"meaningful":.030,
              "conditions":{k:bool(v) for k,v in good.items()},"diagnostics":details,"placebo_gap":placebo_gap,
              "placebo_units":len(placebo),"model_minus_calibration_gap":val(primary-contrast(method="Calibration mean")),
              "status":"supported" if all(good.values()) else ("inadequate panel" if not gate["passed"] else "frozen conjunction not supported")}
    record(RESULT/f"{study}-M-decision.json",result)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("study",choices=["A","B"])
    cli.add_argument("stage",choices=["panel","baseline","score"])
    args=cli.parse_args()
    if args.stage=="panel":
        print(panel(args.study)["passed"])
    else:
        score(args.study,args.stage=="baseline")
