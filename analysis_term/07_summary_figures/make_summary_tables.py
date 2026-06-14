#!/usr/bin/env python3
"""
07_summary_figures / make_summary_tables.py

Rule-based evidence_tier classification; no priority_score.
Key design: Tier2 (2-way + PASS) ranks above Tier3 (3-way + nonPASS).

Inputs:
  05_candidate_filter/{comp}/{comp}.exploratory.tsv           (x3)
  05_candidate_filter/{comp}/{comp}.coding_loose.tsv          (x3)
  05_candidate_filter/{comp}/{comp}.gene_list.exploratory.txt (x3)
  05_candidate_filter/{comp}/{comp}.gene_list.coding_loose.txt(x3)
  06_overlap/gene_level/gene_presence_absence_matrix.tsv
  06_overlap/variant_level/coding_loose_variant_overlap_sets.tsv

Outputs (in 07_summary_figures/):
  1. mutation_gene_count_summary.tsv
  2. candidate_gene_classification.tsv         (all genes incl. Exclude)
  3. report_candidate_gene_tiered_list.tsv     (Tier1–6, no limit)
  4. report_candidate_gene_shortlist_top30.tsv (first 30 of tiered list)
"""

import sys
from pathlib import Path

import pandas as pd


ANALYSIS_BASE = Path("/work/u7862780/result/analysis_term")
STEP05        = ANALYSIS_BASE / "05_candidate_filter"
GENE_LEVEL    = ANALYSIS_BASE / "06_overlap" / "gene_level"
VARIANT_LEVEL = ANALYSIS_BASE / "06_overlap" / "variant_level"
OUT_DIR       = ANALYSIS_BASE / "07_summary_figures"

CELL_LINES = ["T47D", "JIMT1", "MDAMB231"]
COMPARISON_MAP = {
    "T47D":     "T47D_doxR_vs_parent",
    "JIMT1":    "JIMT1_doxR_vs_parent",
    "MDAMB231": "MDAMB231_doxR_vs_parent",
}

# ── consequence sets ──────────────────────────────────────────────────────────

PROTEIN_ALTERING_CSQ = frozenset({
    "missense_variant", "stop_gained", "stop_lost", "start_lost",
    "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant",
    "inframe_insertion", "inframe_deletion", "protein_altering_variant",
    "coding_sequence_variant", "transcript_ablation", "transcript_amplification",
})

SYNONYMOUS_CSQ = frozenset({
    "synonymous_variant", "stop_retained_variant", "start_retained_variant",
})

PROTEIN_TRUNCATING_SPLICE_CSQ = frozenset({
    "frameshift_variant", "stop_gained", "stop_lost", "start_lost",
    "splice_donor_variant", "splice_acceptor_variant",
})

MISSENSE_INFRAME_CSQ = frozenset({
    "missense_variant", "inframe_insertion", "inframe_deletion",
    "protein_altering_variant",
})

UTR_NONCODING_CSQ = frozenset({
    "5_prime_UTR_variant", "3_prime_UTR_variant",
    "intron_variant", "upstream_gene_variant", "downstream_gene_variant",
    "non_coding_transcript_variant", "non_coding_transcript_exon_variant",
    "NMD_transcript_variant",
})

# ── lookup tables ─────────────────────────────────────────────────────────────

# Pairwise overlap group rename: _only → _shared
OVERLAP_GROUP_RENAME = {
    "T47D_JIMT1_only":    "T47D_JIMT1_shared",
    "T47D_MDAMB231_only": "T47D_MDAMB231_shared",
    "JIMT1_MDAMB231_only":"JIMT1_MDAMB231_shared",
}

# Evidence tier → sort key (lower = higher priority)
TIER_ORDER = {
    "Tier1_core_shared_PASS":         0,
    "Tier2_recurrent_PASS":           1,
    "Tier3_shared_nonPASS_caution":   2,
    "Tier4_single_PASS_functional":   3,
    "Tier5_recurrent_low_functional": 4,
    "Tier6_exploratory_only":         5,
    "Exclude":                        6,
}

TIER_TO_SELECTION_CATEGORY = {
    "Tier1_core_shared_PASS":         "shared_3way_PASS_functional",
    "Tier2_recurrent_PASS":           "shared_2way_PASS_functional",
    "Tier3_shared_nonPASS_caution":   "shared_3way_nonPASS_functional_caution",
    "Tier4_single_PASS_functional":   "single_cell_PASS_functional",
    "Tier5_recurrent_low_functional": "recurrent_low_functional_support",
    "Tier6_exploratory_only":         "exploratory_recurrent_only",
    "Exclude":                        "excluded_placeholder_or_weak",
}

# functional_impact_category → sort key
FIC_ORDER = {
    "protein_truncating_or_splice": 0,
    "missense_or_inframe":          1,
    "mixed_or_unclear":             2,
    "UTR_or_non_coding_only":       3,
    "synonymous_only":              4,
}


# ── helpers ───────────────────────────────────────────────────────────────────

def must_exist(p: Path) -> Path:
    if not p.exists():
        sys.exit(f"ERROR: required file missing: {p}")
    return p


def load_tsv_str(p: Path) -> pd.DataFrame:
    return pd.read_csv(
        must_exist(p), sep="\t", dtype=str,
        keep_default_na=False, na_filter=False,
    )


def load_tsv_num(p: Path) -> pd.DataFrame:
    return pd.read_csv(must_exist(p), sep="\t")


def load_gene_list(p: Path) -> set:
    return {
        line.strip()
        for line in must_exist(p).read_text().splitlines()
        if line.strip()
    }


def is_placeholder(gene: str) -> bool:
    s = str(gene).strip()
    return s == "" or s == "." or s.startswith(".")


def dedup_by_vkey(df: pd.DataFrame) -> pd.DataFrame:
    if not {"CHROM", "POS", "REF", "ALT"}.issubset(df.columns):
        return df
    df = df.copy()
    df["_vkey"] = df["CHROM"] + ":" + df["POS"] + ":" + df["REF"] + ">" + df["ALT"]
    return df.drop_duplicates(subset=["_vkey"])


# ── rule-based classifiers ────────────────────────────────────────────────────

def compute_functional_impact_category(csqs: set) -> str:
    if csqs & PROTEIN_TRUNCATING_SPLICE_CSQ:
        return "protein_truncating_or_splice"
    if csqs & MISSENSE_INFRAME_CSQ:
        return "missense_or_inframe"
    if csqs and csqs.issubset(SYNONYMOUS_CSQ):
        return "synonymous_only"
    if csqs and csqs.issubset(UTR_NONCODING_CSQ):
        return "UTR_or_non_coding_only"
    if csqs:
        return "mixed_or_unclear"
    return "mixed_or_unclear"


def compute_evidence_tier(
    n_cod: int, n_exp: int,
    has_pass: bool, has_hm: bool, has_pa: bool,
    syn_only: bool, is_ph: bool,
) -> str:
    """
    First-match-wins. Tier order:
      Tier1: 3-way, PASS, HM/PA
      Tier2: 2-way, PASS, HM/PA          ← ranks above 3-way nonPASS
      Tier3: 3-way, nonPASS, HM/PA
      Tier4: 1-way, PASS, HM/PA
      Tier5: >=2-way, no HM/PA (or 2-way HM/PA but nonPASS)
      Tier6: exploratory-only (n_cod==0, n_exp>=2)
      Exclude: placeholder, synonymous-only, or no evidence
    """
    if is_ph or syn_only:
        return "Exclude"

    has_func = has_hm or has_pa

    if n_cod == 3 and has_pass and has_func:
        return "Tier1_core_shared_PASS"
    if n_cod == 2 and has_pass and has_func:
        return "Tier2_recurrent_PASS"
    if n_cod == 3 and not has_pass and has_func:
        return "Tier3_shared_nonPASS_caution"
    if n_cod == 1 and has_pass and has_func:
        return "Tier4_single_PASS_functional"
    if n_cod >= 2:
        return "Tier5_recurrent_low_functional"
    if n_cod == 0 and n_exp >= 2:
        return "Tier6_exploratory_only"

    return "Exclude"


def compute_selection_reason(
    tier: str, n_cod: int, n_exp: int,
    has_hm: bool, has_pa: bool, is_ph: bool, syn_only: bool,
) -> str:
    impact = "HIGH/MODERATE impact" if has_hm else ("protein-altering" if has_pa else "functional")
    if tier == "Tier1_core_shared_PASS":
        return (
            f"Shared coding-loose gene across all 3 cell lines "
            f"with PASS-supported {impact} variant."
        )
    if tier == "Tier2_recurrent_PASS":
        return (
            f"Two-cell-line recurrent coding-loose gene "
            f"with PASS-supported {impact} variant."
        )
    if tier == "Tier3_shared_nonPASS_caution":
        return (
            f"Shared coding-loose gene across all 3 cell lines "
            f"with {impact} variant, but all variants are non-PASS (filter caution)."
        )
    if tier == "Tier4_single_PASS_functional":
        return (
            f"Cell-line-specific coding-loose gene "
            f"with PASS-supported {impact} variant."
        )
    if tier == "Tier5_recurrent_low_functional":
        func_note = (
            "but no PASS-filtered supporting variants."
            if (has_hm or has_pa)
            else "but no HIGH/MODERATE or protein-altering variant detected."
        )
        return (
            f"Recurrent coding-loose gene in {n_cod} cell lines, {func_note}"
        )
    if tier == "Tier6_exploratory_only":
        return (
            f"Exploratory-tier recurrent gene in {n_exp} cell lines; "
            f"no coding-level evidence."
        )
    if is_ph:
        return "Excluded: placeholder gene identifier."
    if syn_only:
        return "Excluded: only synonymous coding variants observed."
    return (
        "Excluded: insufficient evidence "
        "(single cell line or no PASS support combined with no functional variant)."
    )


def compute_caution(
    n_pass: int, n_total: int,
    syn_only: bool, is_ph: bool, func_impact: str,
) -> str:
    bits = []
    if is_ph:
        bits.append("placeholder_gene")
    else:
        if n_total > 0 and n_pass == 0:
            bits.append("all_nonPASS")
        if syn_only:
            bits.append("synonymous_only")
        if func_impact == "UTR_or_non_coding_only":
            bits.append("low_functional_interpretability")
    return ";".join(bits)


# ── Output 1: mutation_gene_count_summary ─────────────────────────────────────

def build_mutation_gene_count_summary() -> pd.DataFrame:
    rows = []
    for cl in CELL_LINES:
        comp  = COMPARISON_MAP[cl]
        d     = STEP05 / comp
        exp   = load_tsv_str(d / f"{comp}.exploratory.tsv")
        cod   = load_tsv_str(d / f"{comp}.coding_loose.tsv")
        g_exp = load_gene_list(d / f"{comp}.gene_list.exploratory.txt")
        g_cod = load_gene_list(d / f"{comp}.gene_list.coding_loose.txt")

        exp_dd     = dedup_by_vkey(exp)
        cod_dd     = dedup_by_vkey(cod)
        n_exp      = len(exp_dd)
        n_cod      = len(cod_dd)
        n_pass_exp = int((exp_dd["FILTER"] == "PASS").sum()) if "FILTER" in exp_dd.columns else 0
        n_pass_cod = int((cod_dd["FILTER"] == "PASS").sum()) if "FILTER" in cod_dd.columns else 0

        rows.append({
            "cell_line":                       cl,
            "n_variants_exploratory":          n_exp,
            "n_variants_coding_loose":         n_cod,
            "n_genes_exploratory":             len(g_exp),
            "n_genes_coding_loose":            len(g_cod),
            "n_PASS_variants_exploratory":     n_pass_exp,
            "n_PASS_variants_coding_loose":    n_pass_cod,
            "n_nonPASS_variants_exploratory":  n_exp - n_pass_exp,
            "n_nonPASS_variants_coding_loose": n_cod - n_pass_cod,
        })

    return pd.DataFrame(rows, columns=[
        "cell_line",
        "n_variants_exploratory",         "n_variants_coding_loose",
        "n_genes_exploratory",            "n_genes_coding_loose",
        "n_PASS_variants_exploratory",    "n_PASS_variants_coding_loose",
        "n_nonPASS_variants_exploratory", "n_nonPASS_variants_coding_loose",
    ])


# ── Build gene→variant index ──────────────────────────────────────────────────

def build_gene_variant_index() -> tuple:
    """
    Returns:
      gene_vkeys:   dict[gene → set of variant_keys in coding_loose]
      gene_impacts: dict[gene → set of IMPACT tokens]
      gene_csq:     dict[gene → set of consequence terms]
    """
    gene_vkeys   = {}
    gene_impacts = {}
    gene_csq     = {}

    for cl in CELL_LINES:
        comp = COMPARISON_MAP[cl]
        df   = load_tsv_str(STEP05 / comp / f"{comp}.coding_loose.tsv")
        need = {"CHROM", "POS", "REF", "ALT", "SYMBOL", "IMPACT", "Consequence"}
        if not need.issubset(df.columns):
            print(f"  WARNING: {cl} coding_loose missing cols {need - set(df.columns)}")
            continue

        for row in df.itertuples(index=False):
            vk   = f"{row.CHROM}:{row.POS}:{row.REF}>{row.ALT}"
            syms = [s.strip() for s in str(row.SYMBOL).split(",")
                    if s.strip() and not is_placeholder(s.strip())]
            imps = [i.strip() for i in str(row.IMPACT).split(",")
                    if i.strip() and i.strip() != "."]
            csqs = []
            for tok in str(row.Consequence).split(","):
                for term in tok.split("&"):
                    term = term.strip()
                    if term and term != ".":
                        csqs.append(term)

            for gene in syms:
                if gene not in gene_vkeys:
                    gene_vkeys[gene]   = set()
                    gene_impacts[gene] = set()
                    gene_csq[gene]     = set()
                gene_vkeys[gene].add(vk)
                gene_impacts[gene].update(imps)
                gene_csq[gene].update(csqs)

    return gene_vkeys, gene_impacts, gene_csq


# ── Output 2: candidate_gene_classification (all genes) ───────────────────────

def build_candidate_gene_classification(
    gene_vkeys:   dict,
    gene_impacts: dict,
    gene_csq:     dict,
    vset_dict:    dict,
) -> pd.DataFrame:

    matrix = load_tsv_num(GENE_LEVEL / "gene_presence_absence_matrix.tsv")

    int_cols = [
        "T47D_exploratory", "JIMT1_exploratory", "MDAMB231_exploratory",
        "n_cell_lines_exploratory",
        "T47D_coding_loose", "JIMT1_coding_loose", "MDAMB231_coding_loose",
        "n_cell_lines_coding_loose", "is_placeholder_gene",
    ]
    for col in int_cols:
        if col in matrix.columns:
            matrix[col] = pd.to_numeric(matrix[col], errors="coerce").fillna(0).astype(int)

    keep = (
        (matrix["n_cell_lines_coding_loose"] >= 1) |
        (matrix["n_cell_lines_exploratory"]  >= 2) |
        (matrix["is_placeholder_gene"]       == 1)
    )
    df = matrix[keep].copy().reset_index(drop=True)
    print(f"  Gene universe: {len(df):,}")

    rows = []
    for r in df.itertuples(index=False):
        gene  = str(r.gene)
        n_cod = int(r.n_cell_lines_coding_loose)
        n_exp = int(r.n_cell_lines_exploratory)
        is_ph = bool(r.is_placeholder_gene)

        vkeys     = gene_vkeys.get(gene, set())
        n_total   = len(vkeys)
        n_pass    = sum(1 for vk in vkeys if vset_dict.get(vk, {}).get("any_PASS", 0) == 1)
        n_nonpass = n_total - n_pass

        imps = gene_impacts.get(gene, set())
        csqs = gene_csq.get(gene, set())

        has_hm     = any(i in {"HIGH", "MODERATE"} for i in imps)
        has_pa     = bool(csqs & PROTEIN_ALTERING_CSQ)
        has_pass_v = n_pass > 0
        syn_only   = bool(csqs) and csqs.issubset(SYNONYMOUS_CSQ)

        func_impact = compute_functional_impact_category(csqs)

        # Gene class
        if is_ph:
            gene_class = "Exclude_placeholder"
        elif n_cod == 3:
            gene_class = "A_shared_3way_coding"
        elif n_cod == 2:
            gene_class = "B_shared_2way_coding"
        elif n_cod == 1:
            gene_class = "C_cell_line_specific_coding"
        elif n_cod == 0 and n_exp >= 2:
            gene_class = "D_exploratory_recurrent_only"
        else:
            gene_class = "other"

        tier    = compute_evidence_tier(n_cod, n_exp, has_pass_v, has_hm, has_pa, syn_only, is_ph)
        sel_cat = TIER_TO_SELECTION_CATEGORY[tier]
        reason  = compute_selection_reason(tier, n_cod, n_exp, has_hm, has_pa, is_ph, syn_only)
        caution = compute_caution(n_pass, n_total, syn_only, is_ph, func_impact)

        ovlp_cod = OVERLAP_GROUP_RENAME.get(
            str(getattr(r, "overlap_group_coding_loose", "none")),
            str(getattr(r, "overlap_group_coding_loose", "none")),
        )
        ovlp_exp = OVERLAP_GROUP_RENAME.get(
            str(getattr(r, "overlap_group_exploratory", "none")),
            str(getattr(r, "overlap_group_exploratory", "none")),
        )

        rows.append({
            "gene":                            gene,
            "gene_class":                      gene_class,
            "evidence_tier":                   tier,
            "selection_category":              sel_cat,
            "T47D_coding_loose":               int(r.T47D_coding_loose),
            "JIMT1_coding_loose":              int(r.JIMT1_coding_loose),
            "MDAMB231_coding_loose":           int(r.MDAMB231_coding_loose),
            "n_cell_lines_coding_loose":       n_cod,
            "overlap_group_coding_loose":      ovlp_cod,
            "T47D_exploratory":                int(r.T47D_exploratory),
            "JIMT1_exploratory":               int(r.JIMT1_exploratory),
            "MDAMB231_exploratory":            int(r.MDAMB231_exploratory),
            "n_cell_lines_exploratory":        n_exp,
            "overlap_group_exploratory":       ovlp_exp,
            "n_variants_total_coding_loose":   n_total,
            "n_PASS_variants_coding_loose":    n_pass,
            "n_nonPASS_variants_coding_loose": n_nonpass,
            "has_HIGH_or_MODERATE":            int(has_hm),
            "has_protein_altering":            int(has_pa),
            "has_PASS_variant":                int(has_pass_v),
            "functional_impact_category":      func_impact,
            "impacts_summary":                 ";".join(sorted(imps)),
            "consequences_summary":            ";".join(sorted(csqs)),
            "synonymous_only":                 int(syn_only),
            "is_placeholder_gene":             int(is_ph),
            "selection_reason":                reason,
            "caution":                         caution,
        })

    cols = [
        "gene", "gene_class", "evidence_tier", "selection_category",
        "T47D_coding_loose", "JIMT1_coding_loose", "MDAMB231_coding_loose",
        "n_cell_lines_coding_loose", "overlap_group_coding_loose",
        "T47D_exploratory", "JIMT1_exploratory", "MDAMB231_exploratory",
        "n_cell_lines_exploratory", "overlap_group_exploratory",
        "n_variants_total_coding_loose", "n_PASS_variants_coding_loose",
        "n_nonPASS_variants_coding_loose",
        "has_HIGH_or_MODERATE", "has_protein_altering", "has_PASS_variant",
        "functional_impact_category", "impacts_summary", "consequences_summary",
        "synonymous_only", "is_placeholder_gene",
        "selection_reason", "caution",
    ]
    return pd.DataFrame(rows, columns=cols)


# ── Outputs 3 & 4: tiered list and shortlist top30 ────────────────────────────

def build_tiered_list(cls_df: pd.DataFrame) -> pd.DataFrame:
    """
    All non-Exclude genes sorted by tier then within-tier criteria.
    Within-tier sort:
      1. n_cell_lines_coding_loose desc
      2. n_PASS_variants_coding_loose desc
      3. functional_impact_category (protein_truncating_or_splice first)
      4. has_HIGH_or_MODERATE desc
      5. has_protein_altering desc
      6. n_variants_total_coding_loose desc
      7. gene asc
    Adds overall_order and rank_within_tier columns.
    """
    df = cls_df[cls_df["evidence_tier"] != "Exclude"].copy()

    df["_tier_ord"]  = df["evidence_tier"].map(TIER_ORDER).fillna(9).astype(int)
    df["_fic_ord"]   = df["functional_impact_category"].map(FIC_ORDER).fillna(9).astype(int)
    df["_neg_ncod"]  = -df["n_cell_lines_coding_loose"]
    df["_neg_npass"] = -df["n_PASS_variants_coding_loose"]
    df["_no_hm"]     = (df["has_HIGH_or_MODERATE"] == 0).astype(int)
    df["_no_pa"]     = (df["has_protein_altering"] == 0).astype(int)
    df["_neg_ntot"]  = -df["n_variants_total_coding_loose"]

    df = df.sort_values(
        ["_tier_ord", "_neg_ncod", "_neg_npass", "_fic_ord",
         "_no_hm", "_no_pa", "_neg_ntot", "gene"],
        ascending=[True, True, True, True, True, True, True, True],
    ).reset_index(drop=True)

    df.insert(0, "overall_order", range(1, len(df) + 1))
    df["rank_within_tier"] = (
        df.groupby("evidence_tier", sort=False).cumcount() + 1
    )

    keep = [
        "overall_order", "rank_within_tier",
        "gene", "evidence_tier", "gene_class", "selection_category",
        "n_cell_lines_coding_loose", "overlap_group_coding_loose",
        "n_cell_lines_exploratory", "overlap_group_exploratory",
        "n_variants_total_coding_loose", "n_PASS_variants_coding_loose",
        "n_nonPASS_variants_coding_loose",
        "has_HIGH_or_MODERATE", "has_protein_altering", "has_PASS_variant",
        "functional_impact_category", "impacts_summary", "consequences_summary",
        "selection_reason", "caution",
    ]
    return df[keep]


# ── main ──────────────────────────────────────────────────────────────────────

def main() -> None:
    print("[07_summary_figures / make_summary_tables]")
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    print("\n-- [1] mutation_gene_count_summary --")
    mc  = build_mutation_gene_count_summary()
    out = OUT_DIR / "mutation_gene_count_summary.tsv"
    mc.to_csv(out, sep="\t", index=False)
    print(mc.to_string(index=False))
    print(f"  -> {out.name}  ({len(mc)} rows)")

    print("\n-- Building gene→variant index --")
    gene_vkeys, gene_impacts, gene_csq = build_gene_variant_index()
    print(f"  Unique genes indexed: {len(gene_vkeys):,}")

    print("\n-- Loading coding_loose_variant_overlap_sets --")
    vset_df   = load_tsv_num(VARIANT_LEVEL / "coding_loose_variant_overlap_sets.tsv")
    load_cols = [c for c in ["any_PASS", "all_nonPASS"] if c in vset_df.columns]
    vset_dict = vset_df.set_index("variant_key")[load_cols].to_dict("index")
    print(f"  Variant overlap set: {len(vset_dict):,} variants  (cols: {load_cols})")

    print("\n-- [2] candidate_gene_classification --")
    cls_df = build_candidate_gene_classification(gene_vkeys, gene_impacts, gene_csq, vset_dict)
    out = OUT_DIR / "candidate_gene_classification.tsv"
    cls_df.to_csv(out, sep="\t", index=False)
    print(f"  Total genes classified: {len(cls_df):,}")
    print("  gene_class breakdown:")
    for gc in [
        "A_shared_3way_coding", "B_shared_2way_coding",
        "C_cell_line_specific_coding", "D_exploratory_recurrent_only",
        "Exclude_placeholder", "other",
    ]:
        n = int((cls_df["gene_class"] == gc).sum())
        if n:
            print(f"    {gc:<35s}: {n:>5}")
    print("  evidence_tier breakdown:")
    for tier in [
        "Tier1_core_shared_PASS", "Tier2_recurrent_PASS",
        "Tier3_shared_nonPASS_caution", "Tier4_single_PASS_functional",
        "Tier5_recurrent_low_functional", "Tier6_exploratory_only", "Exclude",
    ]:
        n = int((cls_df["evidence_tier"] == tier).sum())
        if n:
            print(f"    {tier:<40s}: {n:>5}")
    print(f"  -> {out.name}")

    print("\n-- [3] report_candidate_gene_tiered_list --")
    tl_df = build_tiered_list(cls_df)
    out   = OUT_DIR / "report_candidate_gene_tiered_list.tsv"
    tl_df.to_csv(out, sep="\t", index=False)
    print(f"  Tiered list: {len(tl_df)} genes (Tier1–6, excluding Exclude)")
    print("  Per-tier counts:")
    for tier in [
        "Tier1_core_shared_PASS", "Tier2_recurrent_PASS",
        "Tier3_shared_nonPASS_caution", "Tier4_single_PASS_functional",
        "Tier5_recurrent_low_functional", "Tier6_exploratory_only",
    ]:
        n = int((tl_df["evidence_tier"] == tier).sum())
        if n:
            print(f"    {tier:<40s}: {n:>5}")
    print(f"  -> {out.name}")

    print("\n-- [4] report_candidate_gene_shortlist_top30 --")
    sl_df = tl_df.head(30).copy()
    out   = OUT_DIR / "report_candidate_gene_shortlist_top30.tsv"
    sl_df.to_csv(out, sep="\t", index=False)
    print(f"  Top-30 shortlist:")
    print(sl_df[[
        "overall_order", "gene", "evidence_tier", "gene_class",
        "has_PASS_variant", "has_HIGH_or_MODERATE",
        "functional_impact_category", "caution",
    ]].to_string(index=False))
    print(f"  -> {out.name}")

    print("\nDone.")


if __name__ == "__main__":
    main()
