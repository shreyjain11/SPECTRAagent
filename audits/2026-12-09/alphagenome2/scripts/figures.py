"""Regenerate website figures entirely from compact numerical results."""

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
from common import F, R

INK = "#192f3b"
GREY = "#586875"
BLUE = "#146485"
TEAL = "#087d70"
RUST = "#a04d29"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.labelcolor": INK,
        "text.color": INK,
        "xtick.color": GREY,
        "ytick.color": GREY,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.edgecolor": "#b6c1c5",
        "svg.fonttype": "none",
        "svg.hashsalt": "ag2-marrow-audit",
        "pdf.fonttype": 42,
        "savefig.facecolor": "white",
    }
)


def canvas(title, sub):
    fig, ax = plt.subplots(1, 2, sharey=True, figsize=(9.0, 4.75))
    fig.subplots_adjust(left=0.103, right=0.979, top=0.735, bottom=0.23, wspace=0.20)
    fig.text(0.045, 0.947, title, fontsize=17, weight="bold", ha="left")
    fig.text(0.045, 0.876, sub, fontsize=10.5, color=GREY, ha="left")
    for a in ax:
        a.set_axisbelow(True)
        a.grid(axis="y", color="#dce3e5", lw=0.7)
        a.tick_params(axis="both", length=0, pad=6)
    return fig, ax


def save(fig, name):
    fig.savefig(F / (name + ".svg"), metadata={"Date": None})
    fig.savefig(F / (name + ".png"), dpi=150)
    plt.close(fig)


def expression():
    fig, axes = canvas(
        "Expression accuracy declines with reference-cell distance",
        "AlphaGenome 2  ·  Human bone marrow  ·  Across-gene rank correlation",
    )
    for panel, a, color, title in zip(
        "AB",
        axes,
        [BLUE, TEAL],
        ["NeurIPS marrow · development", "Femoral marrow · replication"],
    ):
        data = pd.read_csv(R / f"expression_{panel}_curve.tsv", sep="\t")
        x = np.arange(4)
        a.fill_between(
            [-0.22, 3.22],
            data.baseline_lo.iloc[0],
            data.baseline_hi.iloc[0],
            color="#88949c",
            alpha=0.13,
            lw=0,
        )
        a.axhline(data.baseline.iloc[0], color=GREY, ls=(0, (4, 3)), lw=1.4)
        a.errorbar(
            x,
            data.spearman,
            yerr=[data.spearman - data.lo, data.hi - data.spearman],
            capsize=3,
            marker="o",
            ms=6,
            color=color,
            lw=2,
        )
        for i in [0, 3]:
            a.annotate(
                f"{data.spearman.iloc[i]:.3f}",
                (x[i], data.hi.iloc[i]),
                xytext=(0, 6),
                textcoords="offset points",
                fontsize=9,
                color=color,
                ha="center",
            )
        a.set(
            xlim=(-0.32, 3.32),
            ylim=(0.62, 0.903),
            xticks=x,
            xticklabels=["0–2", "3–4", "5–6", "7+"],
        )
        a.set_title(title, loc="left", fontsize=11, pad=13)
    axes[0].set_ylabel("Spearman correlation")
    fig.text(0.54, 0.136, "Cell Ontology distance (edges)", ha="center", fontsize=10)
    fig.text(
        0.045,
        0.073,
        "Dots show AG2 with 95% intervals. Dashed lines show the whole-blood baseline with 95% intervals.",
        fontsize=9,
        color=GREY,
    )
    fig.text(
        0.045,
        0.028,
        "Development · 2,147 genes, 82 genomic blocks. Replication · 2,414 genes, 85 blocks, 9 donors. Each panel has 20 target types.",
        fontsize=8.1,
        color=GREY,
    )
    save(fig, "expression_accuracy")


def variants():
    fig, axes = canvas(
        "Variant-effect direction by distance to the gene",
        "Exploratory  ·  Natural intestinal variant panel  ·  GTEx transverse-colon eQTL slopes",
    )
    data = pd.read_csv(R / "variant_curve.tsv", sep="\t")
    for a, (scope, sub), title in zip(
        axes,
        [
            (k, data[data.scope == k])
            for k in ["benchmark chromosomes", "all released chromosomes"]
        ],
        ["Benchmark chromosomes", "All released chromosomes"],
    ):
        x = np.arange(4)
        for key, low, hi, delta, col, marker in [
            ("accuracy", "correct_lo", "correct_hi", -0.07, RUST, "o"),
            ("baseline", "baseline_lo", "baseline_hi", 0.07, GREY, "s"),
        ]:
            a.errorbar(
                x + delta,
                sub[key],
                yerr=[
                    sub[key] - np.maximum(0, sub[low]),
                    np.minimum(1, sub[hi]) - sub[key],
                ],
                fmt=marker,
                ms=5,
                capsize=3,
                lw=1.3,
                color=col,
                mfc=col if marker == "o" else "white",
            )
        a.axhline(0.5, color="#8f9ba2", lw=0.8, ls=":")
        a.set(
            xlim=(-0.38, 3.38),
            ylim=(-0.03, 1.04),
            xticks=x,
            xticklabels=[
                f"{lab}\n({n:,})"
                for lab, n in zip(["0–5", ">5–25", ">25–100", ">100"], sub.rows)
            ],
        )
        a.set_title(title, loc="left", fontsize=11, pad=13)
    axes[0].set_ylabel("Correct direction")
    axes[0].yaxis.set_major_formatter(PercentFormatter(1, 0))
    fig.text(
        0.54,
        0.116,
        "Distance to the gene’s 5′ boundary (kb) · variant–gene pairs in parentheses",
        ha="center",
        fontsize=9.5,
    )
    fig.legend(
        handles=[
            Line2D([], [], color=RUST, marker="o", ls="none", label="AlphaGenome 2"),
            Line2D(
                [],
                [],
                color=GREY,
                marker="s",
                mfc="white",
                ls="none",
                label="Always predicts ALT increases expression",
            ),
        ],
        loc="lower left",
        bbox_to_anchor=(0.036, 0.035),
        ncol=2,
        frameon=False,
        fontsize=8.6,
        columnspacing=2,
    )
    fig.text(
        0.045,
        0.018,
        "95% intervals use 1-Mb genomic blocks and are clipped to 0–100% here. The nearest benchmark band contains 8 SNVs in 6 blocks.",
        fontsize=8,
        color=GREY,
    )
    save(fig, "variant_direction")


if __name__ == "__main__":
    expression()
    variants()
