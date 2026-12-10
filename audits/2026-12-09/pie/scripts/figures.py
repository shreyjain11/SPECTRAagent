"""Regenerate all website plots solely from compact, saved numerical results."""
import os
from common import *
os.environ.setdefault("MPLCONFIGDIR",str(CACHE/"mpl"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

NAVY="#124b68"; ORANGE="#b14c19"; GREY="#596974"; GRID="#dbe3e7"
NAMES={"agreement":"Training-response agreement","network":"Network proximity","basal":"Basal expression match"}

def style():
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"text.color":"#162d3b","axes.labelcolor":"#253f4e",
        "xtick.color":GREY,"ytick.color":GREY,"axes.spines.top":False,"axes.spines.right":False,
        "axes.edgecolor":"#b0bfc7","axes.titlelocation":"left","svg.fonttype":"none","svg.hashsalt":"pie-audit-v1",
        "savefig.facecolor":"white","figure.facecolor":"white","axes.unicode_minus":True})
def export(fig,name):
    out=ROOT/"figures";out.mkdir(exist_ok=True)
    description="New retrospective calculations using Verma R et al. (2026), PIE: Generalizing perturbation effects across unseen perturbations, contexts and datasets. https://doi.org/10.64898/2026.10.02.756297"
    fig.savefig(out/(name+".svg"),metadata={"Date":None,"Description":description})
    fig.savefig(out/(name+".png"),dpi=155,metadata={"Description":description})
    plt.close(fig)
def plots():
    style()
    curves=pd.concat([pd.read_csv(RESULTS/f"curves_{s}.csv") for s in ["A","B"]])
    tests={k:v for s in ["A","B"] for k,v in read(RESULTS/f"tests_{s}.json").items()}
    gates=read(EVIDENCE/"qualified_panels.json")
    fig,axs=plt.subplots(1,2,figsize=(8.9,3.7),sharey=True)
    fig.subplots_adjust(left=.085,right=.985,bottom=.28,top=.74,wspace=.12)
    fig.text(.085,.94,"How well do expression-response ranks transfer?",fontsize=16,weight="bold")
    fig.text(.085,.855,"Profiles grouped by agreement among the same perturbation’s training responses",fontsize=10.5)
    q=curves[(curves.axis=="agreement")&curves.selected&(curves.levels==5)&(curves.metric=="pie")]
    xlo,xhi=q.similarity.min(),q.similarity.max()
    margin=.06*(xhi-xlo)
    figdata=[]
    for ax,s in zip(axs,["A","B"]):
        sel=curves[(curves.study==s)&(curves.axis=="agreement")&curves.selected&(curves.levels==5)]
        view=sel.iloc[0]["view"];test=tests[f"{s}_agreement_{view}"]
        ctx=", ".join({"k562":"K562","hct116":"HCT116","hek293t":"HEK293T"}[k] for k in test["context_contrasts"])
        ax.set_title(f"{ctx}   ·   {test['n_clusters']} perturbations",fontsize=11,pad=8,weight="bold")
        for var,color,label,marker in [("pie",NAVY,"PIE","o"),("transfer",ORANGE,"Training mean","s")]:
            t=sel[sel.metric==var].sort_values("similarity");figdata.append(t)
            ax.fill_between(t.similarity,t.ci_low,t.ci_high,alpha=.13,color=color,linewidth=0)
            ax.plot(t.similarity,t.estimate,label=label,color=color,marker=marker,linewidth=2,markersize=4.5)
        ax.set_xlim(xhi+margin,xlo-margin);ax.grid(axis="y",color=GRID,linewidth=.65);ax.set_axisbelow(True)
        ax.xaxis.set_major_locator(MaxNLocator(5));ax.set_xlabel("Quintile median of training agreement (ρ)",fontsize=9)
    axs[0].set_ylabel("Predicted vs measured LFC\n(Spearman ρ)",fontsize=10)
    h,l=axs[0].get_legend_handles_labels();fig.legend(h,l,loc="lower left",bbox_to_anchor=(.08,.005),ncol=2,frameon=False)
    fig.text(.53,.043,"New calculations · 95% cluster intervals\nPIE (Verma et al., 2026)",fontsize=8.4,color=GREY)
    pd.concat(figdata).to_csv(RESULTS/"figure_agreement.csv",index=False)
    export(fig,"training-agreement")
    selected=[]
    for k,v in tests.items():
        if not gates[k]["selected"]:continue
        row={"study":k[0],"axis":v["axis"],"view":v["view"],"n_clusters":v["n_clusters"],"disposition":v["disposition"],
            "estimate":v["endpoints"]["pie"]["contrast"],"lo":v["endpoints"]["pie"]["ci"][0],"hi":v["endpoints"]["pie"]["ci"][1]}
        selected.append(row)
    frame=pd.DataFrame(selected);frame.to_csv(RESULTS/"figure_contrasts.csv",index=False)
    fig,ax=plt.subplots(figsize=(8.9,4.25));fig.subplots_adjust(left=.31,right=.975,bottom=.23,top=.73)
    fig.text(.045,.925,"How much accuracy separates the higher and lower similarity groups?",fontsize=13.3,weight="bold")
    fig.text(.045,.835,"Difference in mean within-profile Spearman ρ, with family-adjusted 98.33% intervals",fontsize=10)
    ax.axvline(0,color="#8395a0",lw=1);ax.axvline(.06,ls="--",color="#8b6c43",lw=1)
    for idx,f in enumerate(NAMES):
        for s,col,off,marker in [("A",NAVY,.14,"o"),("B",ORANGE,-.14,"s")]:
            row=frame[(frame.study==s)&(frame.axis==f)].iloc[0];y=2-idx+off
            fill="white" if row.disposition=="exploratory" else col
            ax.errorbar(row.estimate,y,xerr=np.array([[row.estimate-row.lo],[row.hi-row.estimate]]),
                        fmt=marker,color=col,mfc=fill,lw=1.8,markersize=6,capsize=3)
    yl=[]
    for f,name in NAMES.items():
        points=frame[frame.axis==f].set_index("study")
        yl.append(f"{name}\nn = {points.at['A','n_clusters']} / {points.at['B','n_clusters']}")
    ax.set_yticks([2,1,0],yl,fontsize=9.2);ax.set_ylim(-.46,2.55);ax.grid(axis="y",color=GRID)
    ax.spines["left"].set_visible(False);ax.tick_params(axis="y",length=0,pad=9)
    ax.set_xlabel("Higher two quintiles minus lower two quintiles")
    fig.text(.045,.068,"●  K562",color=NAVY,fontsize=9.5)
    fig.text(.23,.068,"■  Orion",color=ORANGE,fontsize=9.5)
    fig.text(.40,.068,"Open = exploratory     Dashed line = 0.06     n = identities (K562 / Orion)",color=GREY,fontsize=8.6)
    fig.text(.045,.014,"New calculations using PIE (Verma et al., 2026)",color=GREY,fontsize=8.2)
    export(fig,"axis-contrasts")
    plot_de()
def plot_de():
    d=pd.read_csv(RESULTS/"de_endpoint_diagnostic.csv")
    fig,axs=plt.subplots(1,2,figsize=(8.9,3.65),sharey=True)
    fig.subplots_adjust(left=.09,right=.98,bottom=.28,top=.71,wspace=.17)
    fig.text(.09,.935,"Does the directly targeted gene change the DE score?",fontsize=15,weight="bold")
    fig.text(.09,.835,"Exploratory new calculations · DE average precision on the common gene vocabulary",fontsize=10)
    for ax,s,name in zip(axs,["A","B"],["K562","HCT116"]):
        t=d[d.study==s]
        ax.set_title(f"{name}   ·   {t.profiles.sum()} profiles",weight="bold",fontsize=10)
        for var,col,label,m in [("incl_self",NAVY,"Target included","o"),("excl_self",ORANGE,"Target excluded","s")]:
            ax.plot(t.five,t[var+"_ap"],marker=m,color=col,label=label,linewidth=2,markersize=4)
            ax.fill_between(t.five,t[var+"_ci_low"],t[var+"_ci_high"],color=col,alpha=.13,linewidth=0)
        ax.set_xlim(5.18,.82);ax.set_xticks(range(1,6));ax.grid(axis="y",color=GRID)
        ax.set_xlabel("Agreement quintile (5 = highest)",fontsize=9)
    axs[0].set_ylabel("Average precision")
    h,l=axs[0].get_legend_handles_labels();fig.legend(h,l,loc="lower left",bbox_to_anchor=(.08,.015),ncol=2,frameon=False)
    fig.text(.61,.045,"Pointwise 95% cluster intervals\nPIE (Verma et al., 2026)",color=GREY,fontsize=8.4)
    export(fig,"de-target-definition")
if __name__=="__main__":plots()
