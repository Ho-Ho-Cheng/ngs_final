#!/usr/bin/env python3
"""
05_candidate_filter — T47D_doxR_vs_parent

Reads the full VEP TSV from step 04 and writes:
  1. {comparison_id}.all_annotated.tsv
  2. {comparison_id}.exploratory.tsv
  3. {comparison_id}.coding_loose.tsv
  4. {comparison_id}.gene_list.exploratory.txt
  5. {comparison_id}.gene_list.coding_loose.txt
"""

import sys
from pathlib import Path
from typing import List, Optional

import pandas as pd


COMPARISON_ID = "T47D_doxR_vs_parent"

INPUT_TSV = Path(
    f"/work/u7862780/result/analysis_term/04_VEP_M2/{COMPARISON_ID}/"
    f"{COMPARISON_ID}.vep.tsv"
)
OUT_DIR = Path(
    f"/work/u7862780/result/analysis_term/05_candidate_filter/{COMPARISON_ID}"
)
# Autosomes only — accept either "chr1" or "1" form
AUTOSOMES = set([f"chr{i}" for i in range(1, 23)] + [str(i) for i in range(1, 23)])

# Coding-loose consequence vocabulary (verbatim from spec)
CODING_LOOSE_TERMS = {
    "missense_variant",
    "synonymous_variant",
    "stop_gained",
    "frameshift_variant",
    "splice_region_variant",
    "splice_donor_variant",
    "splice_acceptor_variant",
    "start_lost",
    "stop_lost",
    "inframe_insertion",
    "inframe_deletion",
    "protein_altering_variant",
    "5_prime_UTR_variant",
    "3_prime_UTR_variant",
}


def load_vep_tsv(path: Path) -> pd.DataFrame:
    """Read bcftools +split-vep TSV as strings; empty cells stay as ''."""
    df = pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
        na_filter=False,
    )
    # Strip leading '#' from the first column header if bcftools emitted one
    first = df.columns[0]
    if first.startswith("#"):
        df = df.rename(columns={first: first.lstrip("#")})
    return df


def find_col(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    for c in candidates:
        if c in df.columns:
            return c
    return None


def build_gene_series(df: pd.DataFrame) -> pd.Series:
    """SYMBOL preferred; fall back to Gene when SYMBOL is empty/missing."""
    has_symbol = "SYMBOL" in df.columns
    has_gene = "Gene" in df.columns
    if has_symbol and has_gene:
        sym = df["SYMBOL"].astype(str).str.strip()
        gen = df["Gene"].astype(str).str.strip()
        return sym.where(sym != "", gen)
    if has_symbol:
        return df["SYMBOL"].astype(str).str.strip()
    if has_gene:
        return df["Gene"].astype(str).str.strip()
    return pd.Series([""] * len(df), index=df.index)


def has_any_coding_term(consequence: str) -> bool:
    """VEP consequences are '&'-joined; True if any term hits the coding set."""
    if not isinstance(consequence, str) or consequence.strip() == "":
        return False
    return bool(set(consequence.split("&")) & CODING_LOOSE_TERMS)


def write_gene_list(genes: pd.Series, out_path: Path) -> int:
    """
    One gene symbol per line, sorted, deduplicated.
    Each SYMBOL field may be comma-separated (one value per VEP transcript row).
    Cleaning rules applied per token after comma-split:
      1. strip whitespace
      2. drop empty strings
      3. drop literal "."
      4. drop tokens that start with "." (placeholder artifacts, e.g. ".," prefix)
    """
    clean: set = set()
    for val in genes.astype(str):
        for token in val.split(","):
            token = token.strip()
            if token and token != "." and not token.startswith("."):
                clean.add(token)
    uniq = sorted(clean)
    out_path.write_text("\n".join(uniq) + ("\n" if uniq else ""))
    return len(uniq)


def main() -> None:
    print(f"[05_candidate_filter] Comparison: {COMPARISON_ID}")
    print(f"  Input : {INPUT_TSV}")
    print(f"  OutDir: {OUT_DIR}")

    if not INPUT_TSV.exists():
        sys.exit(f"ERROR: input VEP TSV not found: {INPUT_TSV}")

    OUT_DIR.mkdir(parents=True, exist_ok=True)

    df = load_vep_tsv(INPUT_TSV)
    print(f"  Loaded {len(df):,} rows x {len(df.columns)} columns")

    if "FILTER" not in df.columns:
        sys.exit(
            "ERROR: FILTER column missing in VEP TSV. "
            "Please rerun Stage 04 with %FILTER in bcftools +split-vep format string."
        )
    print(f"  FILTER column: OK")

    chrom_col = find_col(df, ["CHROM", "Chromosome", "chrom"])
    cons_col = find_col(df, ["Consequence", "consequence"])
    if chrom_col is None:
        sys.exit("ERROR: no chromosome column (CHROM) found in TSV")
    if cons_col is None:
        sys.exit("ERROR: no Consequence column found in TSV")

    gene_series = build_gene_series(df)
    print(
        "  Cols: "
        f"CHROM={chrom_col}, CONS={cons_col}, "
        f"SYMBOL={'yes' if 'SYMBOL' in df.columns else 'no'}, "
        f"Gene={'yes' if 'Gene' in df.columns else 'no'}, "
        f"IMPACT={'yes' if 'IMPACT' in df.columns else 'no'}"
    )

    # ---- 1. all_annotated.tsv ----
    all_out = OUT_DIR / f"{COMPARISON_ID}.all_annotated.tsv"
    df.to_csv(all_out, sep="\t", index=False)
    print(f"  [1] all_annotated   : {len(df):>8,} rows -> {all_out.name}")

    # ---- 2. exploratory.tsv ----
    mask_autosome = df[chrom_col].isin(AUTOSOMES)
    mask_gene = gene_series.astype(str).str.strip() != ""
    mask_cons = df[cons_col].astype(str).str.strip() != ""
    mask_explo = mask_autosome & mask_gene & mask_cons

    explo = df.loc[mask_explo].copy()
    explo_genes = gene_series.loc[mask_explo]
    explo_out = OUT_DIR / f"{COMPARISON_ID}.exploratory.tsv"
    explo.to_csv(explo_out, sep="\t", index=False)
    print(f"  [2] exploratory     : {len(explo):>8,} rows -> {explo_out.name}")

    # ---- 3. coding_loose.tsv ----
    mask_coding = explo[cons_col].apply(has_any_coding_term)
    coding = explo.loc[mask_coding].copy()
    coding_genes = explo_genes.loc[mask_coding]
    coding_out = OUT_DIR / f"{COMPARISON_ID}.coding_loose.tsv"
    coding.to_csv(coding_out, sep="\t", index=False)
    print(f"  [3] coding_loose    : {len(coding):>8,} rows -> {coding_out.name}")

    # ---- 4. gene_list.exploratory.txt ----
    gl_explo_out = OUT_DIR / f"{COMPARISON_ID}.gene_list.exploratory.txt"
    n_explo_g = write_gene_list(explo_genes, gl_explo_out)
    print(f"  [4] gene_list.expl. : {n_explo_g:>8,} genes -> {gl_explo_out.name}")

    # ---- 5. gene_list.coding_loose.txt ----
    gl_coding_out = OUT_DIR / f"{COMPARISON_ID}.gene_list.coding_loose.txt"
    n_coding_g = write_gene_list(coding_genes, gl_coding_out)
    print(f"  [5] gene_list.cod.  : {n_coding_g:>8,} genes -> {gl_coding_out.name}")

    print("Done.")


if __name__ == "__main__":
    main()
