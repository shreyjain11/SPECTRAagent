"""Draw website-sized accuracy figures solely from saved numeric results."""
import os
from pathlib import Path
os.environ.setdefault("MPLCONFIGDIR",str(Path(os.environ.get("TMPDIR","/tmp"))/"cg-audit-mpl"))
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter,MaxNLocator
from matplotlib.lines import Line2D

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/"data"; RESULTS=ROOT/"results"; FIG=ROOT/"figures"
FIG.mkdir(exist_ok=True)
STYLE={"CellGemma":("#126681","o","-"),"Calibration mean":("#C66622","s","--"),"No change":("#66636F","^",":")}
LOC={"A":"Replogle K562","B":"Arc H1"}
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,"axes.spines.right":False,
    "axes.labelcolor":"#25323A","text.color":"#20313B","xtick.color":"#475660","ytick.color":"#475660",
    "axes.edgecolor":"#A3ACB0","svg.fonttype":"none","svg.hashsalt":"CellGemmaRetrospective","figure.facecolor":"white"})


def save(fig,stem):
    fig.savefig(FIG/(stem+".svg"),metadata={"Date":None})
    fig.savefig(FIG/(stem+".png"),dpi=140,facecolor="white")
    plt.close(fig)


def axis_curves(study):
    curves=pd.read_csv(DATA/f"{study}-curves.tsv.gz",sep="\t")
    shapes=json.loads((ROOT/"provenance"/f"{study}-panel.json").read_text())
    titles={"R":"Matched directional recurrence","H":"H1 training recurrence",
            "V":"H1 source expression rank","K":"Nearest training neighborhood",
            "E":"Basal target expression rank"}
    fig,axes=plt.subplots(2,3,figsize=(10.6,6.2))
    fig.subplots_adjust(left=.09,right=.98,top=.79,bottom=.18,wspace=.39,hspace=.78)
    fig.text(.04,.942,f"Accuracy across five reference-similarity axes in {LOC[study]}",weight="bold",fontsize=16)
    role = "Discovery analysis" if study == "A" else "Descriptive analysis after these five axes missed the K562 discovery criteria"
    fig.text(.04,.885,f"{role}. Five prespecified levels.",fontsize=10)
    for ax,key in zip(axes.ravel(),titles):
        subset=curves[(curves.axis==key)&(curves.n_levels==5)&(curves.analysis=="primary")]
        xp=np.array([q["median"] for q in shapes["gates"][key]["levels"]])
        for name,(color,marker,ls) in STYLE.items():
            d=subset[subset.method==name].sort_values("level")
            if not d["mean"].notna().any():
                continue
            ax.fill_between(xp,d.lo99,d.hi99,color=color,alpha=.10,linewidth=0)
            ax.plot(xp,d["mean"],color=color,marker=marker,ls=ls,lw=1.7,ms=4)
        ax.set_title(titles[key],loc="left",fontsize=10.5,weight="bold",pad=6)
        ax.invert_xaxis()
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.grid(axis="y",alpha=.18)
        if key in "RHV":
            ax.yaxis.set_major_formatter(PercentFormatter(1,0))
            ax.set_ylabel("Sign accuracy")
        else:
            ax.set_ylabel("Pearson Δ")
    axes.ravel()[-1].axis("off")
    handles=[Line2D([],[],color=c,marker=m,ls=l,label=t) for t,(c,m,l) in STYLE.items()]
    fig.legend(handles=handles,ncol=3,loc="lower center",bbox_to_anchor=(.5,.063),frameon=False)
    fig.text(.04,.022,"Horizontal position is the median feature value, nearest at left. Shading gives 99% pointwise perturbation-bootstrap intervals.",fontsize=8.5,color="#54646C")
    save(fig,f"{study}-axis-curves")


def dispersion_curves(panels):
    fig,axes=plt.subplots(1,len(panels),figsize=(9,4.6),squeeze=False,sharey=True)
    fig.subplots_adjust(left=.105,right=.985,top=.77,bottom=.24,wspace=.2)
    fig.text(.048,.94,"Continuous error by historical response dispersion",fontsize=16,weight="bold")
    fig.text(.048,.87,"Dispersion is the median absolute deviation of a readout across the calibration conditions.",fontsize=10)
    for i,s in enumerate(panels):
        ax=axes[0,i]
        d=pd.read_csv(DATA/f"{s}-M-curves.tsv",sep="\t")
        meta=json.loads((ROOT/"provenance"/f"{s}-M-panel.json").read_text())
        xp=np.array([q["median_MAD"] for q in meta["levels"]])
        for name,(color,mark,ls) in STYLE.items():
            g=d[(d.n_levels==5)&(d.analysis=="primary")&(d.method==name)].sort_values("level")
            ax.fill_between(xp,g.lower,g.upper,color=color,alpha=.10,linewidth=0)
            ax.plot(xp,g["mean"],color=color,marker=mark,ls=ls,lw=2,ms=5)
        role = "discovery" if s == "A" else "descriptive"
        ax.set_title(f"{LOC[s]} {role}  ·  n = {meta['conditions']}",loc="left",fontsize=10.5,weight="bold")
        ax.set_xlabel("Calibration dispersion (log units)")
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.grid(axis="y",alpha=.18)
    axes[0,0].set_ylabel("Mean absolute error (log units)")
    handles=[Line2D([],[],color=c,marker=m,ls=l,label=t) for t,(c,m,l) in STYLE.items()]
    fig.legend(handles=handles,ncol=3,loc="lower center",bbox_to_anchor=(.5,.066),frameon=False)
    fig.text(.048,.023,"Each value is the mean over perturbations. Shading gives 99.375% pointwise perturbation-bootstrap intervals.",fontsize=8,color="#54646C")
    save(fig,"continuous-error")


def profile_accuracy(panels):
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 4.55))
    fig.subplots_adjust(left=.105, right=.98, top=.77, bottom=.26, wspace=.38)
    fig.text(.05, .94, "Whole-profile accuracy across held-out conditions", weight="bold", fontsize=16)
    fig.text(.05, .875, "New audit estimates with equal weight for each perturbation.", fontsize=10)
    x = np.arange(len(panels))
    summaries = {s: json.loads((RESULTS / f"{s}-summary.json").read_text()) for s in panels}
    for ax, metric, label in zip(axes, ["Pearson delta", "Within 0.10"],
                                 ["Mean Pearson Δ", "Readouts within 0.10 log units"]):
        for j, (name, (color, marker, _)) in enumerate(STYLE.items()):
            for i, s in enumerate(panels):
                summary = summaries[s]
                row = next(r for r in summary["profile"] if r["method"] == name and r["metric"] == metric)
                if row["mean"] is None:
                    continue
                lo, hi = row["interval"]
                point = row["mean"]
                ax.errorbar(i + (j - 1) * .12, point, yerr=[[point - lo], [hi - point]],
                            fmt=marker, color=color, ms=6, capsize=3, lw=1.8)
        labels = [f"{LOC[s]}\n{summaries[s]['coverage']['cases']} conditions" for s in panels]
        ax.set_xticks(x, labels)
        ax.set_xlim(-.45, len(panels) - .55)
        ax.grid(axis="y", alpha=.18)
        ax.set_title(label, loc="left", fontsize=11, weight="bold")
        if metric == "Within 0.10":
            ax.yaxis.set_major_formatter(PercentFormatter(1, 0))
        else:
            ax.axhline(0, color="#879399", lw=.8)
    handles = [Line2D([], [], color=c, marker=m, ls="", label=t) for t,(c,m,_) in STYLE.items()]
    fig.legend(handles=handles, ncol=3, loc="lower center", bbox_to_anchor=(.5, .09), frameon=False)
    fig.text(.05,.033,"Whiskers give 99.17% perturbation-bootstrap intervals. Pearson Δ is undefined for a zero-change profile.",fontsize=8.5,color="#54646C")
    save(fig, "profile-accuracy")


def draw():
    panels=[s for s in "AB" if (DATA/f"{s}-S-curves.tsv").exists()]
    if not panels:raise FileNotFoundError("Missing condition-scored curve data")
    fig,aa=plt.subplots(1,len(panels),figsize=(9,4.45),squeeze=False,sharey=True)
    fig.subplots_adjust(left=.105,right=.985,top=.77,bottom=.23,wspace=.19)
    fig.text(.057,.94,"Predicting shifts within 0.10 log-expression units",fontsize=16,fontweight="bold")
    fig.text(.057,.87,"Readouts grouped by how often they stayed near baseline in the calibration screen",fontsize=10)
    for i,s in enumerate(panels):
        ax=aa[0,i];d=pd.read_csv(DATA/f"{s}-S-curves.tsv",sep="\t")
        meta=json.loads((ROOT/"provenance"/f"{s}-S-panel.json").read_text())
        xpos=np.array([q["median"] for q in meta["levels"]])
        for name,(color,mark,ls) in STYLE.items():
            g=d[(d.n_levels==5)&(d.analysis=="primary")&(d.method==name)].sort_values("level")
            y=g["mean"].to_numpy(); ax.fill_between(xpos,g.lo,g.hi,color=color,alpha=.10,linewidth=0)
            ax.plot(xpos,y,marker=mark,ls=ls,color=color,lw=2.1,ms=5.5,label=name)
        role = "discovery" if s == "A" else "confirmation"
        ax.set_title(f"{LOC[s]} {role}  ·  n = {meta['conditions']}",fontsize=10.5,loc="left",weight="bold",pad=9)
        ax.set_xlabel("Calibration shifts within 0.10 of baseline")
        ax.invert_xaxis();ax.xaxis.set_major_locator(MaxNLocator(4));ax.xaxis.set_major_formatter(PercentFormatter(1,0))
        ax.yaxis.set_major_formatter(PercentFormatter(1,0));ax.grid(axis="y",alpha=.17)
    aa[0,0].set_ylabel("Shifts predicted within tolerance")
    handles=[Line2D([],[],color=c,marker=m,ls=l,label=t) for t,(c,m,l) in STYLE.items()]
    fig.legend(handles=handles,ncol=3,loc="lower center",bbox_to_anchor=(.5,.069),frameon=False)
    fig.text(.057,.025,"Shading shows 99.17% pointwise intervals from resampling perturbations. Nearest reference level is at left.",fontsize=8,color="#54646C")
    save(fig,"absolute-accuracy")

    fig,axes=plt.subplots(1,2,figsize=(9,4.35),gridspec_kw={"width_ratios":[1.25,1]})
    fig.subplots_adjust(left=.19,right=.98,top=.75,bottom=.23,wspace=.62)
    fig.text(.035,.94,"Accuracy differences across five prospective axes",fontsize=16,weight="bold")
    fig.text(.035,.86,"Nearest minus farthest level for the frozen CellGemma pipeline",fontsize=10)
    labels={"R":"Matched\nrecurrence","H":"H1 training\nrecurrence","V":"H1 source\nexpression","K":"Training\nneighborhood","E":"Basal target\nvisibility"}
    for ax,keys,title in zip(axes,["RHV","KE"],["Readout-level sign accuracy","Whole-profile Pearson Δ"]):
        for i,s in enumerate(panels):
            tab=json.loads((RESULTS/f"{s}-decisions.json").read_text())
            for j,k in enumerate(keys):
                row=next(x for x in tab if x["axis"]==k);v=row["difference"];lo,hi=row["ci99"];y=len(keys)-1-j+(i-.5)*.21
                ax.errorbar(v,y,xerr=[[v-lo],[hi-v]],fmt="o" if s=="A" else "D",capsize=3,color=("#126681" if s=="A" else "#AD5226"),ms=5)
        ax.set_yticks(np.arange(len(keys)),[labels[k] for k in keys[::-1]])
        ax.tick_params(axis="y",length=0);ax.set_ylim(-.55,len(keys)-.45);ax.axvline(0,ls=":",color="#6B7375")
        ax.grid(axis="x",alpha=.16);ax.set_title(title,loc="left",fontsize=11,weight="bold")
        if keys=="RHV":ax.xaxis.set_major_formatter(PercentFormatter(1,0));ax.set_xlabel("Sign-accuracy difference")
        else:ax.set_xlabel("Pearson Δ difference")
    h=[Line2D([],[],ls="",marker=m,color=c,label=(LOC[s]+(" discovery" if s=="A" else " descriptive"))) for s,m,c in [(s,"o" if s=="A" else "D","#126681" if s=="A" else "#AD5226") for s in panels]]
    fig.legend(handles=h,ncol=2,frameon=False,loc="lower center",bbox_to_anchor=(.53,.035))
    fig.text(.035,.02,"Whiskers show the original 99% perturbation-bootstrap intervals. Replication status is reported separately.",fontsize=8,color="#54646C")
    save(fig,"five-axes")
    dispersion_curves(panels)
    profile_accuracy(panels)
    for study in panels:
        axis_curves(study)
    

if __name__=="__main__":draw()
