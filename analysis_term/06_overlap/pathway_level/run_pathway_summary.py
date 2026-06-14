#!/usr/bin/env python3
"""
06_overlap / pathway_level / run_pathway_summary.py

Manual / exploratory pathway tagging for the doxorubicin-resistance project.

This is *not* a formal pathway enrichment (no hypergeometric / GSEA / KEGG
mapping). Each pathway below is hand-curated against a hardcoded gene-symbol
list, chosen for relevance to doxorubicin resistance phenotypes. The gene
sets are intentionally short and non-exhaustive; treat the output as an
overview, not a statistical result. A proper enrichment step (gProfiler /
clusterProfiler / Reactome web service) should replace this later.

Inputs:
  06_overlap/gene_level/gene_presence_absence_matrix.tsv
    columns: gene, T47D, JIMT1, MDAMB231, n_cell_lines

Outputs (in this folder):
  1. pathway_summary_manual.tsv
       columns: pathway, gene, T47D, JIMT1, MDAMB231, n_cell_lines
       — one row per (pathway, gene) hit; a gene may appear under multiple
         pathways if it is curated into more than one set.

  2. pathway_count_summary.tsv
       columns: pathway,
                n_genes_total,
                n_genes_in_2plus_cell_lines,
                n_genes_in_3_cell_lines
       — counts derived from pathway_summary_manual.tsv.
"""

import sys
from pathlib import Path

import pandas as pd


INPUT_MATRIX = Path(
    "/work/u7862780/result/analysis_term/06_overlap/gene_level/"
    "gene_presence_absence_matrix.tsv"
)
OUT_DIR = Path("/work/u7862780/result/analysis_term/06_overlap/pathway_level")

CELL_LINES = ["T47D", "JIMT1", "MDAMB231"]


# ---------------------------------------------------------------------------
# Manual pathway gene sets (HGNC symbols).
#
# Curated from common textbook / review knowledge of doxorubicin-resistance
# biology. They overlap (e.g. ATM appears in both DNA damage response and p53
# signaling) which is expected — a gene can legitimately belong to multiple
# pathways.
#
# These are *not* a substitute for a real pathway database. Expect false
# negatives (missing members) and some debatable inclusions.
# ---------------------------------------------------------------------------
PATHWAY_GENES: dict[str, set[str]] = {
    "DNA_damage_response_repair": {
        "ATM", "ATR", "BRCA1", "BRCA2", "PALB2", "TP53BP1", "MDC1", "H2AFX",
        "CHEK1", "CHEK2", "MRE11", "NBN", "RAD50", "RAD51", "RAD51B", "RAD51C",
        "RAD51D", "RAD52", "RAD54L", "XRCC1", "XRCC2", "XRCC3", "XRCC4",
        "XRCC5", "XRCC6", "PRKDC", "LIG1", "LIG3", "LIG4", "ERCC1", "ERCC2",
        "ERCC3", "ERCC4", "ERCC5", "ERCC6", "MSH2", "MSH3", "MSH6", "MLH1",
        "MLH3", "PMS1", "PMS2", "BLM", "WRN", "FANCA", "FANCB", "FANCC",
        "FANCD2", "FANCE", "FANCF", "FANCG", "FANCI", "FANCL", "FANCM",
        "PARP1", "PARP2", "POLB", "POLD1", "POLE", "POLH", "RPA1", "RPA2",
        "RPA3", "TOP1", "TOP2A", "TOP2B", "RNF8", "RNF168", "UIMC1",
    },
    "apoptosis": {
        "BAX", "BAK1", "BCL2", "BCL2L1", "BCL2L11", "MCL1", "BID", "BAD",
        "BIK", "BMF", "PMAIP1", "BBC3", "HRK", "BCL2L2",
        "CASP3", "CASP6", "CASP7", "CASP8", "CASP9", "CASP10",
        "APAF1", "FAS", "FASLG", "FADD", "TNF", "TNFRSF1A", "TNFRSF10A",
        "TNFRSF10B", "TRADD", "RIPK1", "RIPK3",
        "XIAP", "BIRC2", "BIRC3", "BIRC5", "BIRC6",
        "DIABLO", "CYCS", "AIFM1", "ENDOG", "HTRA2",
    },
    "cell_cycle": {
        "CDK1", "CDK2", "CDK4", "CDK6", "CDK7",
        "CCNA1", "CCNA2", "CCNB1", "CCNB2",
        "CCND1", "CCND2", "CCND3", "CCNE1", "CCNE2", "CCNH",
        "CDKN1A", "CDKN1B", "CDKN2A", "CDKN2B", "CDKN2C", "CDKN2D",
        "RB1", "RBL1", "RBL2",
        "E2F1", "E2F2", "E2F3", "E2F4", "E2F5",
        "MYC", "MDM2", "MDM4",
        "WEE1", "CDC25A", "CDC25B", "CDC25C", "CDC20", "CDC6", "CDC7",
        "FOXM1", "AURKA", "AURKB", "PLK1", "PLK2", "PLK3", "PLK4",
        "TTK", "BUB1", "BUB1B", "BUB3", "MAD2L1", "MAD2L2",
    },
    "drug_transport_ABC": {
        "ABCB1", "ABCB4", "ABCB11",
        "ABCC1", "ABCC2", "ABCC3", "ABCC4", "ABCC5", "ABCC6", "ABCC10",
        "ABCC11", "ABCC12",
        "ABCG2",
        "ABCA1", "ABCA2", "ABCA3",
        "SLCO1B1", "SLCO1B3", "SLCO2B1",
        "SLC22A1", "SLC22A2", "SLC22A3", "SLC22A6", "SLC22A8",
    },
    "oxidative_stress": {
        "SOD1", "SOD2", "SOD3", "CAT",
        "GPX1", "GPX2", "GPX3", "GPX4", "GPX7", "GPX8",
        "GSR", "GCLC", "GCLM",
        "GSTP1", "GSTM1", "GSTM2", "GSTM3", "GSTM4", "GSTT1", "GSTT2",
        "GSTA1", "GSTA2", "GSTA4", "GSTK1", "GSTO1",
        "NFE2L2", "KEAP1", "HMOX1", "HMOX2", "NQO1", "NQO2",
        "TXN", "TXN2", "TXNRD1", "TXNRD2", "TXNRD3",
        "PRDX1", "PRDX2", "PRDX3", "PRDX4", "PRDX5", "PRDX6",
        "NOX1", "NOX3", "NOX4", "NOX5", "CYBB", "CYBA",
    },
    "p53_signaling": {
        "TP53", "TP63", "TP73", "MDM2", "MDM4",
        "ATM", "ATR", "CHEK1", "CHEK2",
        "CDKN1A", "CDKN2A",
        "BAX", "BBC3", "PMAIP1", "PERP", "TP53I3", "TP53INP1",
        "GADD45A", "GADD45B", "GADD45G",
        "SESN1", "SESN2", "SESN3",
        "DDB2", "RRM2B", "EI24", "FAS",
        "USP7", "USP10", "PPM1D", "TIGAR",
    },
    "PI3K_AKT_MAPK": {
        # PI3K-AKT-mTOR
        "PIK3CA", "PIK3CB", "PIK3CD", "PIK3CG",
        "PIK3R1", "PIK3R2", "PIK3R3",
        "AKT1", "AKT2", "AKT3", "PTEN", "PDPK1",
        "MTOR", "RPTOR", "RICTOR", "MLST8",
        "TSC1", "TSC2", "RHEB",
        "GSK3A", "GSK3B",
        "FOXO1", "FOXO3", "FOXO4",
        "EIF4EBP1", "RPS6KB1", "RPS6KB2",
        # RAS/RAF/MEK/ERK
        "KRAS", "HRAS", "NRAS",
        "BRAF", "ARAF", "RAF1",
        "MAP2K1", "MAP2K2", "MAP2K3", "MAP2K4", "MAP2K6", "MAP2K7",
        "MAPK1", "MAPK3", "MAPK8", "MAPK9", "MAPK10",
        "MAPK11", "MAPK12", "MAPK13", "MAPK14",
        "JUN", "JUND", "FOS", "FOSL1", "FOSL2", "ELK1", "ELK4",
        "MYC",
    },
}


def load_matrix(path: Path) -> pd.DataFrame:
    if not path.exists():
        sys.exit(f"ERROR: presence/absence matrix not found: {path}")
    df = pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
        na_filter=False,
    )
    if "gene" not in df.columns:
        sys.exit("ERROR: 'gene' column missing from matrix")
    for cl in CELL_LINES:
        if cl not in df.columns:
            sys.exit(f"ERROR: '{cl}' column missing from matrix")
        df[cl] = pd.to_numeric(df[cl], errors="coerce").fillna(0).astype(int)
    if "n_cell_lines" in df.columns:
        df["n_cell_lines"] = (
            pd.to_numeric(df["n_cell_lines"], errors="coerce").fillna(0).astype(int)
        )
    else:
        df["n_cell_lines"] = df[CELL_LINES].sum(axis=1)
    return df


def build_pathway_detail(matrix: pd.DataFrame) -> pd.DataFrame:
    """For each pathway, keep rows whose gene symbol is in the curated set."""
    matrix_by_gene = matrix.set_index("gene")
    rows = []
    for pathway, gene_set in PATHWAY_GENES.items():
        hits = sorted(gene_set & set(matrix_by_gene.index))
        for g in hits:
            r = matrix_by_gene.loc[g]
            rows.append({
                "pathway": pathway,
                "gene": g,
                "T47D": int(r["T47D"]),
                "JIMT1": int(r["JIMT1"]),
                "MDAMB231": int(r["MDAMB231"]),
                "n_cell_lines": int(r["n_cell_lines"]),
            })
    return pd.DataFrame(rows, columns=[
        "pathway", "gene", "T47D", "JIMT1", "MDAMB231", "n_cell_lines",
    ])


def build_pathway_counts(detail: pd.DataFrame) -> pd.DataFrame:
    """Per-pathway counts; pathways with zero hits are still listed as 0/0/0."""
    rows = []
    for pathway in PATHWAY_GENES:
        sub = detail[detail["pathway"] == pathway]
        n_total = len(sub)
        n_2plus = int((sub["n_cell_lines"] >= 2).sum())
        n_3 = int((sub["n_cell_lines"] == 3).sum())
        rows.append({
            "pathway": pathway,
            "n_genes_total": n_total,
            "n_genes_in_2plus_cell_lines": n_2plus,
            "n_genes_in_3_cell_lines": n_3,
        })
    return pd.DataFrame(rows, columns=[
        "pathway",
        "n_genes_total",
        "n_genes_in_2plus_cell_lines",
        "n_genes_in_3_cell_lines",
    ])


def main() -> None:
    print("[06_overlap / pathway_level]  (manual exploratory tagging)")
    print(f"  Input  : {INPUT_MATRIX}")
    print(f"  OutDir : {OUT_DIR}")
    print(f"  Pathways defined: {len(PATHWAY_GENES)}")

    OUT_DIR.mkdir(parents=True, exist_ok=True)

    matrix = load_matrix(INPUT_MATRIX)
    print(f"  Loaded matrix: {len(matrix):,} genes")

    detail = build_pathway_detail(matrix)
    detail_out = OUT_DIR / "pathway_summary_manual.tsv"
    detail.to_csv(detail_out, sep="\t", index=False)
    print(f"  [1] pathway_summary_manual : {len(detail):>6,} rows -> {detail_out.name}")

    counts = build_pathway_counts(detail)
    counts_out = OUT_DIR / "pathway_count_summary.tsv"
    counts.to_csv(counts_out, sep="\t", index=False)
    print(f"  [2] pathway_count_summary  : {len(counts):>6,} rows -> {counts_out.name}")

    # Brief per-pathway preview
    print("\n  Per-pathway counts:")
    for _, r in counts.iterrows():
        print(
            f"    {r['pathway']:<30s} "
            f"total={r['n_genes_total']:>4d}  "
            f"2+={r['n_genes_in_2plus_cell_lines']:>4d}  "
            f"3 ={r['n_genes_in_3_cell_lines']:>4d}"
        )

    print("\nDone.")


if __name__ == "__main__":
    main()
