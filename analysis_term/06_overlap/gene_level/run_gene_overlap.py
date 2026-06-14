#!/usr/bin/env python3
"""
06_overlap / gene_level / run_gene_overlap.py

Cross-cell-line gene-level overlap from step 05 candidate gene lists.

Inputs (6 files = 3 cell lines x 2 tiers):
  05_candidate_filter/{comp}/{comp}.gene_list.exploratory.txt
  05_candidate_filter/{comp}/{comp}.gene_list.coding_loose.txt

Outputs (9 files):
  [preserved]
  1. exploratory_gene_union.tsv
  2. exploratory_gene_intersection_3way.tsv
  3. exploratory_gene_pairwise_overlap.tsv
  4. coding_loose_gene_union.tsv
  5. coding_loose_gene_intersection_3way.tsv
  6. coding_loose_gene_pairwise_overlap.tsv

  [new]
  7. gene_overlap_summary.tsv
       columns: filter_level, overlap_group, n_genes, description
  8. gene_presence_absence_matrix.tsv
       columns: gene,
                T47D_exploratory, JIMT1_exploratory, MDAMB231_exploratory,
                n_cell_lines_exploratory,
                T47D_coding_loose, JIMT1_coding_loose, MDAMB231_coding_loose,
                n_cell_lines_coding_loose,
                overlap_group_exploratory, overlap_group_coding_loose,
                is_placeholder_gene
  9. coding_loose_gene_overlap_sets.tsv
       columns: gene, overlap_group,
                T47D, JIMT1, MDAMB231, n_cell_lines,
                is_shared_3way, is_pairwise_shared, is_cell_line_specific,
                is_placeholder_gene
"""

import sys
from pathlib import Path

import pandas as pd


INPUT_BASE = Path("/work/u7862780/result/analysis_term/05_candidate_filter")
OUT_DIR    = Path("/work/u7862780/result/analysis_term/06_overlap/gene_level")

CELL_LINES = ["T47D", "JIMT1", "MDAMB231"]
COMPARISON_MAP = {
    "T47D":     "T47D_doxR_vs_parent",
    "JIMT1":    "JIMT1_doxR_vs_parent",
    "MDAMB231": "MDAMB231_doxR_vs_parent",
}
TIERS = ["exploratory", "coding_loose"]
PAIRS = [
    ("T47D", "JIMT1"),
    ("T47D", "MDAMB231"),
    ("JIMT1", "MDAMB231"),
]

GROUP_ORDER = [
    "shared_3way",
    "T47D_JIMT1_only",
    "T47D_MDAMB231_only",
    "JIMT1_MDAMB231_only",
    "T47D_only",
    "JIMT1_only",
    "MDAMB231_only",
]
GROUP_DESCRIPTIONS = {
    "shared_3way":           "Present in all 3 cell lines",
    "T47D_JIMT1_only":       "Present in T47D and JIMT1 only",
    "T47D_MDAMB231_only":    "Present in T47D and MDAMB231 only",
    "JIMT1_MDAMB231_only":   "Present in JIMT1 and MDAMB231 only",
    "T47D_only":             "T47D-specific",
    "JIMT1_only":            "JIMT1-specific",
    "MDAMB231_only":         "MDAMB231-specific",
}


# ── helpers ───────────────────────────────────────────────────────────────────

def is_placeholder_gene(gene: str) -> bool:
    s = str(gene).strip()
    return s == "" or s == "." or s.startswith(".")


def classify_overlap(presence: dict) -> str:
    """Map {cell_line: 0/1} to an overlap_group label."""
    present = [cl for cl in CELL_LINES if presence[cl]]
    n = len(present)
    if n == 3:
        return "shared_3way"
    if n == 2:
        return "_".join(present) + "_only"
    if n == 1:
        return present[0] + "_only"
    return "none"


def load_gene_set(path: Path) -> set:
    if not path.exists():
        sys.exit(f"ERROR: gene list not found: {path}")
    return {line.strip() for line in path.read_text().splitlines() if line.strip()}


def load_tier_sets(tier: str) -> dict:
    sets = {}
    for cl in CELL_LINES:
        comp = COMPARISON_MAP[cl]
        p = INPUT_BASE / comp / f"{comp}.gene_list.{tier}.txt"
        sets[cl] = load_gene_set(p)
        print(f"  [{tier:<13s}] {cl:<10s}: {len(sets[cl]):>6,} genes  ({p.name})")
    return sets


def intersect_all(sets: dict) -> set:
    it = iter(sets.values())
    out = next(it).copy()
    for s in it:
        out &= s
    return out


def union_all(sets: dict) -> set:
    return set().union(*sets.values())


# ── preserved outputs ─────────────────────────────────────────────────────────

def write_union(sets: dict, out_path: Path) -> int:
    union = sorted(union_all(sets))
    pd.DataFrame({"gene": union}).to_csv(out_path, sep="\t", index=False)
    print(f"    union               ({len(union):>6,} genes) -> {out_path.name}")
    return len(union)


def write_intersection_3way(sets: dict, out_path: Path) -> int:
    inter = sorted(intersect_all(sets))
    pd.DataFrame({"gene": inter}).to_csv(out_path, sep="\t", index=False)
    print(f"    intersection_3way   ({len(inter):>6,} genes) -> {out_path.name}")
    return len(inter)


def write_pairwise(sets: dict, out_path: Path) -> int:
    rows = []
    for a, b in PAIRS:
        sa, sb = sets[a], sets[b]
        overlap = sa & sb
        union_pair = sa | sb
        jaccard = len(overlap) / len(union_pair) if union_pair else 0.0
        rows.append({
            "pair":      f"{a}_vs_{b}",
            "left":      a,
            "right":     b,
            "n_left":    len(sa),
            "n_right":   len(sb),
            "n_overlap": len(overlap),
            "jaccard":   round(jaccard, 6),
            "genes":     ";".join(sorted(overlap)),
        })
    df = pd.DataFrame(rows, columns=[
        "pair", "left", "right", "n_left", "n_right", "n_overlap", "jaccard", "genes",
    ])
    df.to_csv(out_path, sep="\t", index=False)
    print(f"    pairwise_overlap    ({len(rows)} pairs)    -> {out_path.name}")
    return len(rows)


# ── new outputs ───────────────────────────────────────────────────────────────

def write_gene_overlap_summary(tier_sets: dict, out_path: Path) -> int:
    """gene_overlap_summary.tsv — gene counts per (filter_level, overlap_group)."""
    rows = []
    for tier in TIERS:
        sets = tier_sets[tier]
        counts = {grp: 0 for grp in GROUP_ORDER}
        for g in union_all(sets):
            pres = {cl: int(g in sets[cl]) for cl in CELL_LINES}
            grp  = classify_overlap(pres)
            if grp in counts:
                counts[grp] += 1
        for grp in GROUP_ORDER:
            rows.append({
                "filter_level":  tier,
                "overlap_group": grp,
                "n_genes":       counts[grp],
                "description":   GROUP_DESCRIPTIONS[grp],
            })
    df = pd.DataFrame(rows, columns=["filter_level", "overlap_group", "n_genes", "description"])
    df.to_csv(out_path, sep="\t", index=False)
    print(f"    gene_overlap_summary    ({len(df)} rows) -> {out_path.name}")
    return len(df)


def write_presence_absence_matrix(tier_sets: dict, out_path: Path) -> int:
    """gene_presence_absence_matrix.tsv — both tiers, all cell lines."""
    all_genes = sorted(
        union_all(tier_sets["exploratory"]) | union_all(tier_sets["coding_loose"])
    )
    rows = []
    for g in all_genes:
        exp = {cl: int(g in tier_sets["exploratory"][cl])  for cl in CELL_LINES}
        cod = {cl: int(g in tier_sets["coding_loose"][cl]) for cl in CELL_LINES}
        n_exp = sum(exp.values())
        n_cod = sum(cod.values())
        rows.append({
            "gene":                        g,
            "T47D_exploratory":            exp["T47D"],
            "JIMT1_exploratory":           exp["JIMT1"],
            "MDAMB231_exploratory":        exp["MDAMB231"],
            "n_cell_lines_exploratory":    n_exp,
            "T47D_coding_loose":           cod["T47D"],
            "JIMT1_coding_loose":          cod["JIMT1"],
            "MDAMB231_coding_loose":       cod["MDAMB231"],
            "n_cell_lines_coding_loose":   n_cod,
            "overlap_group_exploratory":   classify_overlap(exp) if n_exp > 0 else "none",
            "overlap_group_coding_loose":  classify_overlap(cod) if n_cod > 0 else "none",
            "is_placeholder_gene":         int(is_placeholder_gene(g)),
        })
    cols = [
        "gene",
        "T47D_exploratory", "JIMT1_exploratory", "MDAMB231_exploratory",
        "n_cell_lines_exploratory",
        "T47D_coding_loose", "JIMT1_coding_loose", "MDAMB231_coding_loose",
        "n_cell_lines_coding_loose",
        "overlap_group_exploratory", "overlap_group_coding_loose",
        "is_placeholder_gene",
    ]
    df = pd.DataFrame(rows, columns=cols)
    df.to_csv(out_path, sep="\t", index=False)
    print(f"    presence/absence matrix ({len(df):>6,} genes) -> {out_path.name}")
    return len(df)


def write_coding_loose_gene_overlap_sets(sets: dict, out_path: Path) -> int:
    """coding_loose_gene_overlap_sets.tsv — one row per gene in coding_loose union."""
    all_genes = sorted(union_all(sets))
    rows = []
    for g in all_genes:
        pres = {cl: int(g in sets[cl]) for cl in CELL_LINES}
        n    = sum(pres.values())
        grp  = classify_overlap(pres) if n > 0 else "none"
        rows.append({
            "gene":                  g,
            "overlap_group":         grp,
            "T47D":                  pres["T47D"],
            "JIMT1":                 pres["JIMT1"],
            "MDAMB231":              pres["MDAMB231"],
            "n_cell_lines":          n,
            "is_shared_3way":        int(n == 3),
            "is_pairwise_shared":    int(n == 2),
            "is_cell_line_specific": int(n == 1),
            "is_placeholder_gene":   int(is_placeholder_gene(g)),
        })
    cols = [
        "gene", "overlap_group",
        "T47D", "JIMT1", "MDAMB231", "n_cell_lines",
        "is_shared_3way", "is_pairwise_shared", "is_cell_line_specific",
        "is_placeholder_gene",
    ]
    df = pd.DataFrame(rows, columns=cols)
    df.to_csv(out_path, sep="\t", index=False)
    print(f"    coding_loose overlap sets ({len(df):>6,} genes) -> {out_path.name}")
    return len(df)


# ── main ──────────────────────────────────────────────────────────────────────

def main() -> None:
    print("[06_overlap / gene_level]")
    print(f"  Input base : {INPUT_BASE}")
    print(f"  OutDir     : {OUT_DIR}")

    OUT_DIR.mkdir(parents=True, exist_ok=True)

    tier_sets: dict = {}

    for tier in TIERS:
        print(f"\n-- Tier: {tier} --")
        sets = load_tier_sets(tier)
        tier_sets[tier] = sets
        write_union(sets,              OUT_DIR / f"{tier}_gene_union.tsv")
        write_intersection_3way(sets,  OUT_DIR / f"{tier}_gene_intersection_3way.tsv")
        write_pairwise(sets,           OUT_DIR / f"{tier}_gene_pairwise_overlap.tsv")

    print("\n-- New outputs --")
    write_gene_overlap_summary(
        tier_sets,
        OUT_DIR / "gene_overlap_summary.tsv",
    )
    write_presence_absence_matrix(
        tier_sets,
        OUT_DIR / "gene_presence_absence_matrix.tsv",
    )
    write_coding_loose_gene_overlap_sets(
        tier_sets["coding_loose"],
        OUT_DIR / "coding_loose_gene_overlap_sets.tsv",
    )

    print("\nDone.")


if __name__ == "__main__":
    main()
