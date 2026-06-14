#!/usr/bin/env python3
"""
07_summary_figures / plot_results.py

Generate three bar-plot PDFs from step 07 summary tables.
No pathway analysis.

Inputs:
  07_summary_figures/mutation_gene_count_summary.tsv    (from make_summary_tables.py)
  07_summary_figures/candidate_gene_classification.tsv  (from make_summary_tables.py)
  06_overlap/gene_level/gene_overlap_summary.tsv

Outputs (in this folder):
  1. mutation_gene_count_barplot.pdf
  2. gene_overlap_summary_plot.pdf
  3. gene_class_barplot.pdf
"""

import sys
from pathlib import Path

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
except ImportError as e:
    sys.exit(
        f"ERROR: required package missing: {e.name}\n"
        "Install via: pip install --user matplotlib pandas numpy"
    )

ANALYSIS_BASE = Path("/work/u7862780/result/analysis_term")
STEP07        = ANALYSIS_BASE / "07_summary_figures"
GENE_LEVEL    = ANALYSIS_BASE / "06_overlap" / "gene_level"

CELL_LINES = ["T47D", "JIMT1", "MDAMB231"]


def must_exist(p: Path) -> Path:
    if not p.exists():
        sys.exit(f"ERROR: required input missing: {p}")
    return p


def label_bars(ax, bars, fmt="{:,}"):
    for b in bars:
        h = b.get_height()
        if h > 0:
            ax.text(
                b.get_x() + b.get_width() / 2, h,
                fmt.format(int(h)),
                ha="center", va="bottom", fontsize=7,
            )


# ── Plot 1: mutation_gene_count_barplot ───────────────────────────────────────

def plot_mutation_gene_counts(out_pdf: Path) -> None:
    df = pd.read_csv(must_exist(STEP07 / "mutation_gene_count_summary.tsv"), sep="\t")
    df = df.set_index("cell_line").loc[CELL_LINES].reset_index()

    x = np.arange(len(df))
    w = 0.28

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))

    # Left: variant counts
    b1 = ax1.bar(x - w,   df["n_variants_exploratory"],        w, label="exploratory",          color="#5B9BD5")
    b2 = ax1.bar(x,       df["n_variants_coding_loose"],       w, label="coding_loose",          color="#ED7D31")
    b3 = ax1.bar(x + w,   df["n_PASS_variants_coding_loose"],  w, label="PASS (coding_loose)",   color="#70AD47")
    ax1.set_xticks(x)
    ax1.set_xticklabels(df["cell_line"])
    ax1.set_ylabel("Unique variants (CHROM:POS:REF>ALT)")
    ax1.set_title("Variant counts per cell line\n(doxR vs parent)")
    ax1.legend(fontsize=8)
    ax1.grid(axis="y", linestyle=":", alpha=0.5)
    for bars in (b1, b2, b3):
        label_bars(ax1, bars)

    # Right: gene counts
    b4 = ax2.bar(x - w / 2, df["n_genes_exploratory"],  w, label="exploratory",  color="#5B9BD5")
    b5 = ax2.bar(x + w / 2, df["n_genes_coding_loose"], w, label="coding_loose", color="#ED7D31")
    ax2.set_xticks(x)
    ax2.set_xticklabels(df["cell_line"])
    ax2.set_ylabel("Unique genes")
    ax2.set_title("Gene counts per cell line\n(doxR vs parent)")
    ax2.legend(fontsize=8)
    ax2.grid(axis="y", linestyle=":", alpha=0.5)
    for bars in (b4, b5):
        label_bars(ax2, bars)

    fig.suptitle(
        "Mutation and gene count summary — 3 breast cancer cell lines  (doxorubicin resistance)",
        fontsize=10, fontweight="bold",
    )
    fig.tight_layout()
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"  -> {out_pdf.name}")


# ── Plot 2: gene_overlap_summary_plot ─────────────────────────────────────────

def plot_gene_overlap_summary(out_pdf: Path) -> None:
    df = pd.read_csv(must_exist(GENE_LEVEL / "gene_overlap_summary.tsv"), sep="\t")

    GROUP_ORDER = [
        "shared_3way",
        "T47D_JIMT1_only",
        "T47D_MDAMB231_only",
        "JIMT1_MDAMB231_only",
        "T47D_only",
        "JIMT1_only",
        "MDAMB231_only",
    ]
    LABEL_MAP = {
        "shared_3way":           "3-way\nshared",
        "T47D_JIMT1_only":       "T47D\n+JIMT1",
        "T47D_MDAMB231_only":    "T47D\n+MDA231",
        "JIMT1_MDAMB231_only":   "JIMT1\n+MDA231",
        "T47D_only":             "T47D\nonly",
        "JIMT1_only":            "JIMT1\nonly",
        "MDAMB231_only":         "MDA231\nonly",
    }
    TIER_COLORS = {"exploratory": "#5B9BD5", "coding_loose": "#ED7D31"}
    TIERS       = ["exploratory", "coding_loose"]

    fig, axes = plt.subplots(2, 1, figsize=(10, 8), sharex=False)

    for ax, tier in zip(axes, TIERS):
        sub  = (
            df[df["filter_level"] == tier]
            .set_index("overlap_group")
            .reindex(GROUP_ORDER)
        )
        vals    = sub["n_genes"].fillna(0).astype(int).tolist()
        xlabels = [LABEL_MAP.get(g, g) for g in GROUP_ORDER]
        bars = ax.bar(
            range(len(GROUP_ORDER)), vals,
            color=TIER_COLORS[tier], alpha=0.85, edgecolor="white",
        )
        ax.set_xticks(range(len(GROUP_ORDER)))
        ax.set_xticklabels(xlabels, fontsize=9)
        ax.set_ylabel("Genes")
        ax.set_title(f"{tier} tier")
        ax.grid(axis="y", linestyle=":", alpha=0.5)
        label_bars(ax, bars)

    fig.suptitle(
        "Gene overlap across 3 cell lines — exploratory vs coding_loose tiers",
        fontsize=10, fontweight="bold",
    )
    fig.tight_layout()
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"  -> {out_pdf.name}")


# ── Plot 3: gene_class_barplot ────────────────────────────────────────────────

def plot_gene_class(out_pdf: Path) -> None:
    df = pd.read_csv(must_exist(STEP07 / "candidate_gene_classification.tsv"), sep="\t")

    CLASS_ORDER = [
        "A_shared_3way_coding",
        "B_shared_2way_coding",
        "C_cell_line_specific_coding",
        "D_exploratory_recurrent_only",
        "Exclude_placeholder",
        "other",
    ]
    LABEL_MAP = {
        "A_shared_3way_coding":        "A\n3-way coding",
        "B_shared_2way_coding":        "B\n2-way coding",
        "C_cell_line_specific_coding": "C\n1-way coding",
        "D_exploratory_recurrent_only":"D\nexp recurrent",
        "Exclude_placeholder":         "Excl.\nplaceholder",
        "other":                       "other",
    }
    COLOR_MAP = {
        "A_shared_3way_coding":        "#70AD47",
        "B_shared_2way_coding":        "#FFC000",
        "C_cell_line_specific_coding": "#5B9BD5",
        "D_exploratory_recurrent_only":"#A5A5A5",
        "Exclude_placeholder":         "#FF4444",
        "other":                       "#CCCCCC",
    }

    counts  = df["gene_class"].value_counts()
    present = [c for c in CLASS_ORDER if c in counts.index]
    vals    = [int(counts[c]) for c in present]
    labels  = [LABEL_MAP.get(c, c) for c in present]
    colors  = [COLOR_MAP.get(c, "#CCCCCC") for c in present]

    fig, ax = plt.subplots(figsize=(9, 5))
    bars = ax.bar(range(len(present)), vals, color=colors, edgecolor="white", linewidth=0.8)
    ax.set_xticks(range(len(present)))
    ax.set_xticklabels(labels, fontsize=9)
    ax.set_ylabel("Number of genes")
    ax.set_title(
        "Candidate gene classification\n"
        "(coding_loose evidence + exploratory recurrence; no pathway filter)",
        fontsize=10,
    )
    ax.grid(axis="y", linestyle=":", alpha=0.5)
    label_bars(ax, bars)

    fig.tight_layout()
    fig.savefig(out_pdf)
    plt.close(fig)
    print(f"  -> {out_pdf.name}")


# ── main ──────────────────────────────────────────────────────────────────────

def main() -> None:
    print("[07_summary_figures / plot_results]")
    STEP07.mkdir(parents=True, exist_ok=True)

    plot_mutation_gene_counts(STEP07 / "mutation_gene_count_barplot.pdf")
    plot_gene_overlap_summary(STEP07 / "gene_overlap_summary_plot.pdf")
    plot_gene_class(STEP07 / "gene_class_barplot.pdf")

    print("\nDone.")


if __name__ == "__main__":
    main()
