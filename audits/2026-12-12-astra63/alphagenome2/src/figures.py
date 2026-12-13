"""Pure rendering, no downloads. Run from the bundle root."""

from pathlib import Path
import sys, json
import pandas as pd, numpy as np
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter

R = Path("results")
O = Path("figures")
O.mkdir(exist_ok=True)
ink = "#152D3B"
muted = "#405967"
blue = "#005B90"
orange = "#AC4C11"
teal = "#047C73"
grid = "#D9E2E5"
neutral = "#738790"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "text.color": ink,
        "axes.labelcolor": muted,
        "xtick.color": muted,
        "ytick.color": muted,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.edgecolor": grid,
        "axes.linewidth": 1,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "svg.fonttype": "none",
        "svg.hashsalt": "audit",
        "savefig.facecolor": "white",
    }
)


def read(path):
    return json.loads(Path(path).read_text())


def frame(title, strap, labels, foot, sub):
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 6.15))
    fig.subplots_adjust(left=0.091, right=0.970, bottom=0.266, top=0.698, wspace=0.235)
    fig.text(0.039, 0.939, strap.upper(), weight="bold", color=teal, fontsize=10.1)
    fig.text(0.039, 0.868, title, weight="bold", fontsize=20.5)
    fig.text(0.039, 0.816, sub, color=muted, fontsize=11.5)
    for ax, lab in zip(axes, labels):
        ax.set_title(lab, loc="left", fontweight="bold", fontsize=12.2, pad=13)
        ax.grid(axis="y", lw=0.8, color=grid)
        ax.set_axisbelow(True)
        ax.tick_params(pad=6, labelsize=10.4)
    fig.add_artist(
        Line2D(
            [0.039, 0.965],
            [0.128, 0.128],
            transform=fig.transFigure,
            color=grid,
            lw=0.9,
        )
    )
    fig.text(0.039, 0.044, foot, fontsize=10.0, color=muted, linespacing=1.5)
    return fig, axes


def line(x, name, color=blue, marker="o", style="-"):
    return Line2D(
        [],
        [],
        color=color,
        label=name,
        marker=marker,
        lw=2,
        linestyle=style,
        markersize=6,
    )


def legend(fig, handles):
    fig.legend(
        handles=handles,
        loc="center",
        bbox_to_anchor=(0.513, 0.164),
        ncols=len(handles),
        frameon=False,
        fontsize=10.9,
        handlelength=2.0,
        columnspacing=2.3,
    )


def save(fig, name):
    for ext in ["svg", "png"]:
        fig.savefig(
            O / (name + "." + ext),
            dpi=120,
            metadata={"Date": None} if ext == "svg" else {},
        )
    plt.close(fig)


def err(ax, x, y, l, h, col, marker="o", style="-", shift=0, lw=2.25):
    ax.errorbar(
        np.asarray(x) + shift,
        y,
        yerr=[np.array(y) - l, h - np.array(y)],
        color=col,
        marker=marker,
        ls=style,
        ms=6.6,
        capsize=3.0,
        elinewidth=1.5,
        mew=1.3,
        lw=lw,
        markerfacecolor="white" if marker == "s" else col,
        zorder=4 if col == blue else 3,
    )


def exprdata(p):
    d = pd.read_csv(R / (p + "_curve.csv"))
    gate = read("provenance/" + p + "_gate.json")
    met = read(R / (p + "_metrics.json"))
    return d, gate, met


def expression():
    sets = [exprdata(p) for p in "AB"]
    labels = [
        f"{head}   ·   {g['donors']} donors, {g['genes']:,} genes"
        for head, (_, g, m) in zip(["BoneMarrowMap", "GSE308956"], sets)
    ]
    fig, axes = frame(
        "Closer cell types preserve more expression signal",
        "AlphaGenome 2    /    FOLD_1    /    Human marrow",
        labels,
        "Each point averages four alternative labels per target. Numbers below ranks show similarity on training loci.\nBars show 95% donor intervals. The external atlas lookup is an additional diagnostic. Zero indicates no linear alignment.",
        "Correlation of cell-specific deviations across held-out genes. Higher values indicate better agreement.",
    )
    x = np.arange(5)
    for p, ax, (df, gate, m) in zip("AB", axes, sets):
        data = df[df.grouping.eq("level")]
        g = data[data.metric.eq("r")]
        ext = pd.read_csv(R / (p + "_extra_curve.csv")).query('arm=="external"')
        sim = data[data.metric.eq("sim")]["mean"]
        ax.axhline(0, lw=1.1, color=neutral)
        err(ax, x, ext["mean"], ext.lo, ext.hi, orange, "s", "--", 0.065)
        err(ax, x, g["mean"], g.lo, g.hi, blue, shift=-0.065)
        ax.set_xticks(
            x,
            [
                a + "\n" + f"{s:.3f}"
                for a, s in zip(["1–4", "5–8", "9–12", "13–16", "17–20"], sim)
            ],
        )
        ax.set_xlim(-0.42, 4.42)
        ax.set_ylim(-0.245, 0.335)
        ax.set_yticks([-0.2, -0.1, 0, 0.1, 0.2, 0.3])
        gap = m["primary"]
        ax.text(
            0.98,
            0.93,
            f"Closest − farthest    {gap['mean']:.3f}",
            ha="right",
            va="top",
            transform=ax.transAxes,
            weight="bold",
            color=ink,
            fontsize=10.7,
        )
        ax.text(
            0.98,
            0.84,
            f"95% CI    {gap['lo']:.3f} to {gap['hi']:.3f}",
            ha="right",
            va="top",
            transform=ax.transAxes,
            color=muted,
            fontsize=10.5,
        )
    axes[0].set_ylabel("Cell-specific Pearson r", labelpad=9)
    legend(
        fig,
        [
            line(None, "AlphaGenome 2"),
            line(None, "Independent atlas lookup", orange, "s", "--"),
        ],
    )
    save(fig, "reference_transfer")


def profile():
    sets = [exprdata(p) for p in "AB"]
    fig, axes = frame(
        "Overall expression can hide a loss of specificity",
        "AlphaGenome 2    /    Correct label and alternative references",
        ["Cell-specific deviations", "Overall expression profiles"],
        "The first point uses the matching catalogue label. It is outside the five alternative groups in the primary test.\nBars show 95% donor intervals. Results are conditional on the tested genes, donors’ eligible cell types and source menu.",
        "The same donors and genes are scored with and without removing average expression for each gene.",
    )
    for p, (df, g, m), col, mk in zip("AB", sets, [blue, orange], ["o", "s"]):
        for k, ax in zip(["r", "raw"], axes):
            d = df[(df.metric == k) & (df.grouping == "level")]
            y = pd.concat(
                [pd.DataFrame([m["matched"][k]]), d[["mean", "lo", "hi"]]],
                ignore_index=True,
            )
            shift = -0.06 if p == "A" else 0.06
            for ix in (slice(0, 1), slice(1, None)):
                err(
                    ax,
                    np.arange(6)[ix],
                    y["mean"].iloc[ix],
                    y.lo.iloc[ix],
                    y.hi.iloc[ix],
                    col,
                    mk,
                    "-" if p == "A" else "--",
                    shift,
                )
            ax.set_xticks(range(6), ["Match", "1–4", "5–8", "9–12", "13–16", "17–20"])
            ax.set_xlim(-0.5, 5.5)
    for ax in axes:
        ax.axvline(0.48, ls=":", lw=1.2, c=neutral)
    axes[0].axhline(0, lw=1.2, c=neutral)
    axes[0].set_ylim(-0.23, 0.6)
    axes[1].set_ylim(0.6, 0.89)
    axes[0].set_ylabel("Pearson r", labelpad=10)
    legend(
        fig,
        [
            line(None, "BoneMarrowMap  ·  28 donors"),
            line(None, "GSE308956  ·  8 donors", orange, "s", "--"),
        ],
    )
    save(fig, "specificity")


def genomic():
    fig, axes = frame(
        "Accuracy did not fall steadily with genomic distance",
        "Exploratory    /    AlphaGenome 2    /    Matched marrow labels",
        ["BoneMarrowMap   ·   1,301 genes", "GSE308956   ·   1,306 genes"],
        "Groups are quartiles of distance to the nearest padded training window, with mean similarity shown below each group.\nBars show 95% intervals from 999 genomic block resamples. Gene composition also changes across the four groups.",
        "Cell-specific accuracy with the matched label, ordered by distance from the nearest training window.",
    )
    for p, ax in zip("AB", axes):
        d = pd.read_csv(R / (p + "_distance.csv"))
        err(ax, d.level, d.r, d.lo, d.hi, blue)
        ax.set_xticks(
            d.level, [f"{int(n)} genes\n{s:.3f}" for n, s in zip(d.n, d.similarity)]
        )
        ax.set_xlim(0.57, 4.43)
        ax.set_ylim(0.23, 0.62)
    axes[0].set_ylabel("Cell-specific Pearson r", labelpad=8)
    legend(fig, [line(None, "AlphaGenome 2  ·  FOLD_1")])
    save(fig, "genomic_distance")


def variant():
    ids = ["609", "021"]
    m = [read(R / (i + "_metrics.json"))["overall"] for i in ids]
    labs = [
        f"{n}   ·   {k['n']} pairs, {k['clusters']} clusters"
        for n, k in zip(["OneK1K", "BLUEPRINT"], m)
    ]
    fig, axes = frame(
        "Distant variant estimates have wide uncertainty",
        "Exploratory    /    AlphaGenome 2    /    Resting monocytes",
        labs,
        "Bins give distance to the annotated gene start in kilobases. Bars show 95% intervals from 1,999 clustered resamples.\nSelected natural SNVs only. Labels are marginal associations. The planned distance test lacked precision.",
        "Share of predicted signs agreeing with the measured association of the alternate allele with expression.",
    )
    for i, ax, a in zip(ids, axes, m):
        d = pd.read_csv(R / (i + "_curve.csv")).query('grouping=="band"')
        x = np.arange(len(d))
        err(ax, x, d.accuracy, d.lo, d.hi, blue, "o", "none", -0.095)
        err(
            ax, x, d.positive_baseline, d.base_lo, d.base_hi, orange, "s", "none", 0.095
        )
        ax.axhline(0.5, ls="--", lw=1.2, color=neutral)
        ax.set_ylim(-0.02, 1.09)
        ax.set_xlim(-0.47, 3.47)
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.set_xticks(
            x,
            [
                f"{a}\nn = {n}"
                for a, n in zip(["<10", "10–<50", "50–<200", "≥200"], d.n)
            ],
        )
        ax.text(
            0.04,
            0.93,
            f"Overall agreement    {a['accuracy']:.1%}",
            transform=ax.transAxes,
            fontweight="bold",
            fontsize=11,
        )
    axes[0].set_ylabel("Sign agreement", labelpad=7)
    legend(
        fig,
        [
            line(None, "AlphaGenome 2", style="none"),
            line(None, "Always positive", orange, "s", "none"),
            line(None, "Chance", neutral, None, "--"),
        ],
    )
    save(fig, "variant_direction")


if __name__ == "__main__":
    expression()
    profile()
    genomic()
    if "expression" not in sys.argv:
        variant()
