#!/usr/bin/env python3
"""
06_overlap / variant_level / run_variant_overlap.py

Cross-cell-line variant-level overlap from step 05 candidate TSVs.

Inputs (6 files = 3 cell lines x 2 tiers):
  05_candidate_filter/{comp}/{comp}.exploratory.tsv
  05_candidate_filter/{comp}/{comp}.coding_loose.tsv

Variant-key strategy (priority order, decided per-input from column availability):
  1. CHROM + POS + REF + ALT   -> "{CHROM}:{POS}:{REF}>{ALT}"
  2. Uploaded_variation        -> raw VEP id string
  3. Location + Allele         -> "{Location}:{Allele}"

FILTER is per-variant; all transcript rows for the same variant should share
the same value. If they differ, unique values are joined with ';'.

Outputs (8 files):
  [preserved]
  1. exploratory_variant_union.tsv
       columns: variant_key, T47D, JIMT1, MDAMB231, n_cell_lines,
                T47D_FILTER, JIMT1_FILTER, MDAMB231_FILTER
  2. exploratory_variant_intersection_3way.tsv
       columns: variant_key, T47D_FILTER, JIMT1_FILTER, MDAMB231_FILTER
  3. exploratory_variant_pairwise_overlap.tsv
  4. coding_loose_variant_union.tsv
  5. coding_loose_variant_intersection_3way.tsv
  6. coding_loose_variant_pairwise_overlap.tsv

  [new]
  7. variant_overlap_summary.tsv
       columns: filter_level, overlap_group, n_variants, description
  8. coding_loose_variant_overlap_sets.tsv
       columns: variant_key, overlap_group,
                T47D, JIMT1, MDAMB231, n_cell_lines,
                T47D_FILTER, JIMT1_FILTER, MDAMB231_FILTER,
                any_PASS, all_nonPASS
"""

import sys
from pathlib import Path

import pandas as pd


INPUT_BASE = Path("/work/u7862780/result/analysis_term/05_candidate_filter")
OUT_DIR    = Path("/work/u7862780/result/analysis_term/06_overlap/variant_level")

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


def load_tsv(path: Path) -> pd.DataFrame:
    if not path.exists():
        sys.exit(f"ERROR: TSV not found: {path}")
    df = pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
        na_filter=False,
    )
    first = df.columns[0]
    if first.startswith("#"):
        df = df.rename(columns={first: first.lstrip("#")})
    return df


def detect_key_strategy(df: pd.DataFrame) -> str:
    cols = set(df.columns)
    if {"CHROM", "POS", "REF", "ALT"}.issubset(cols):
        return "CHROM_POS_REF_ALT"
    if "Uploaded_variation" in cols:
        return "Uploaded_variation"
    if {"Location", "Allele"}.issubset(cols):
        return "Location_Allele"
    raise ValueError(
        "No usable variant-key columns. "
        "Expected CHROM/POS/REF/ALT, or Uploaded_variation, or Location+Allele."
    )


def build_keys(df: pd.DataFrame, strategy: str) -> pd.Series:
    if strategy == "CHROM_POS_REF_ALT":
        return (
            df["CHROM"].astype(str) + ":" +
            df["POS"].astype(str) + ":" +
            df["REF"].astype(str) + ">" +
            df["ALT"].astype(str)
        )
    if strategy == "Uploaded_variation":
        return df["Uploaded_variation"].astype(str)
    if strategy == "Location_Allele":
        return df["Location"].astype(str) + ":" + df["Allele"].astype(str)
    raise ValueError(f"Unknown strategy: {strategy}")


def load_variant_set(path: Path) -> tuple[set[str], dict[str, str], str]:
    """Read a step 05 TSV and return:
    - set of unique variant keys
    - dict mapping variant_key -> FILTER value
    - key strategy used

    FILTER is per-variant, so all transcript rows for the same variant
    should share the same value. If they differ, unique values are joined
    with ';' and a WARNING is printed.
    """
    df = load_tsv(path)
    strategy = detect_key_strategy(df)

    if "FILTER" not in df.columns:
        sys.exit(f"ERROR: FILTER column missing in {path}")

    keys = build_keys(df, strategy)
    mask = keys.astype(str).str.strip() != ""
    df = df[mask].copy()
    keys = keys[mask]
    df["_vkey"] = keys.values

    filter_map: dict[str, str] = {}
    warn_count = 0
    for vkey, grp in df.groupby("_vkey", sort=False):
        unique_filters = sorted(
            {v.strip() for v in grp["FILTER"].astype(str) if v.strip()}
        )
        if not unique_filters:
            fval = "."
        elif len(unique_filters) == 1:
            fval = unique_filters[0]
        else:
            fval = ";".join(unique_filters)
            warn_count += 1
            print(f"    WARNING: {vkey} has multiple FILTER values: {fval}")
        filter_map[str(vkey)] = fval

    if warn_count:
        print(f"    WARNING: {warn_count} variant(s) had inconsistent FILTER values")

    return set(filter_map.keys()), filter_map, strategy


def load_tier_sets(
    tier: str,
) -> tuple[dict[str, set[str]], dict[str, dict[str, str]]]:
    sets: dict[str, set[str]] = {}
    filter_maps: dict[str, dict[str, str]] = {}
    for cl in CELL_LINES:
        comp = COMPARISON_MAP[cl]
        p = INPUT_BASE / comp / f"{comp}.{tier}.tsv"
        s, fmap, strat = load_variant_set(p)
        sets[cl] = s
        filter_maps[cl] = fmap
        print(
            f"  [{tier:<13s}] {cl:<10s}: "
            f"{len(s):>8,} unique variants  (key={strat})  ({p.name})"
        )
    return sets, filter_maps


def intersect_all(sets: dict[str, set[str]]) -> set[str]:
    it = iter(sets.values())
    out = next(it).copy()
    for s in it:
        out &= s
    return out


def union_all(sets: dict[str, set[str]]) -> set[str]:
    return set().union(*sets.values())


def write_union(
    sets: dict[str, set[str]],
    filter_maps: dict[str, dict[str, str]],
    out_path: Path,
) -> int:
    """Union with per-cell-line presence flags, n_cell_lines, and FILTER values."""
    union = sorted(union_all(sets))
    rows = []
    for v in union:
        present = {cl: int(v in sets[cl]) for cl in CELL_LINES}
        filters = {
            f"{cl}_FILTER": filter_maps[cl].get(v, ".") if v in sets[cl] else "."
            for cl in CELL_LINES
        }
        rows.append({
            "variant_key": v,
            **present,
            "n_cell_lines": sum(present.values()),
            **filters,
        })
    df = pd.DataFrame(
        rows,
        columns=(
            ["variant_key"] + CELL_LINES + ["n_cell_lines"]
            + [f"{cl}_FILTER" for cl in CELL_LINES]
        ),
    )
    df.to_csv(out_path, sep="\t", index=False)
    print(f"    union               ({len(df):>8,} variants) -> {out_path.name}")
    return len(df)


def write_intersection_3way(
    sets: dict[str, set[str]],
    filter_maps: dict[str, dict[str, str]],
    out_path: Path,
) -> int:
    inter = sorted(intersect_all(sets))
    rows = []
    for v in inter:
        filters = {f"{cl}_FILTER": filter_maps[cl].get(v, ".") for cl in CELL_LINES}
        rows.append({"variant_key": v, **filters})
    df = pd.DataFrame(
        rows,
        columns=["variant_key"] + [f"{cl}_FILTER" for cl in CELL_LINES],
    )
    df.to_csv(out_path, sep="\t", index=False)
    print(f"    intersection_3way   ({len(inter):>8,} variants) -> {out_path.name}")
    return len(inter)


def write_pairwise(sets: dict[str, set[str]], out_path: Path) -> int:
    rows = []
    for a, b in PAIRS:
        sa, sb = sets[a], sets[b]
        overlap = sa & sb
        union_pair = sa | sb
        jaccard = (len(overlap) / len(union_pair)) if union_pair else 0.0
        rows.append({
            "pair": f"{a}_vs_{b}",
            "left": a,
            "right": b,
            "n_left": len(sa),
            "n_right": len(sb),
            "n_overlap": len(overlap),
            "jaccard": round(jaccard, 6),
            "variants": ";".join(sorted(overlap)),
        })
    df = pd.DataFrame(rows, columns=[
        "pair", "left", "right", "n_left", "n_right",
        "n_overlap", "jaccard", "variants",
    ])
    df.to_csv(out_path, sep="\t", index=False)
    print(f"    pairwise_overlap    ({len(rows)} pairs)         -> {out_path.name}")
    return len(rows)


def write_variant_overlap_summary(
    all_tier_sets: dict,
    out_path: Path,
) -> int:
    """variant_overlap_summary.tsv — variant counts per (filter_level, overlap_group)."""
    rows = []
    for tier in TIERS:
        sets = all_tier_sets[tier]
        counts = {grp: 0 for grp in GROUP_ORDER}
        for v in set().union(*sets.values()):
            pres = {cl: int(v in sets[cl]) for cl in CELL_LINES}
            grp  = classify_overlap(pres)
            if grp in counts:
                counts[grp] += 1
        for grp in GROUP_ORDER:
            rows.append({
                "filter_level":  tier,
                "overlap_group": grp,
                "n_variants":    counts[grp],
                "description":   GROUP_DESCRIPTIONS[grp],
            })
    df = pd.DataFrame(rows, columns=["filter_level", "overlap_group", "n_variants", "description"])
    df.to_csv(out_path, sep="\t", index=False)
    print(f"    variant_overlap_summary  ({len(df)} rows) -> {out_path.name}")
    return len(df)


def write_coding_loose_variant_overlap_sets(
    sets: dict,
    filter_maps: dict,
    out_path: Path,
) -> int:
    """coding_loose_variant_overlap_sets.tsv — one row per variant in coding_loose union."""
    union = sorted(set().union(*sets.values()))
    rows = []
    for v in union:
        pres = {cl: int(v in sets[cl]) for cl in CELL_LINES}
        n    = sum(pres.values())
        grp  = classify_overlap(pres) if n > 0 else "none"
        filt = {
            f"{cl}_FILTER": filter_maps[cl].get(v, ".") if pres[cl] else "."
            for cl in CELL_LINES
        }
        present_filters = [
            filter_maps[cl].get(v, "") for cl in CELL_LINES if pres[cl]
        ]
        any_pass  = int(any(f == "PASS" for f in present_filters))
        all_nonpass = int(all(f != "PASS" for f in present_filters) and len(present_filters) > 0)
        rows.append({
            "variant_key":  v,
            "overlap_group": grp,
            "T47D":         pres["T47D"],
            "JIMT1":        pres["JIMT1"],
            "MDAMB231":     pres["MDAMB231"],
            "n_cell_lines": n,
            **filt,
            "any_PASS":     any_pass,
            "all_nonPASS":  all_nonpass,
        })
    cols = [
        "variant_key", "overlap_group",
        "T47D", "JIMT1", "MDAMB231", "n_cell_lines",
        "T47D_FILTER", "JIMT1_FILTER", "MDAMB231_FILTER",
        "any_PASS", "all_nonPASS",
    ]
    df = pd.DataFrame(rows, columns=cols)
    df.to_csv(out_path, sep="\t", index=False)
    print(f"    coding_loose overlap sets ({len(df):>8,} variants) -> {out_path.name}")
    return len(df)


def main() -> None:
    print("[06_overlap / variant_level]")
    print(f"  Input base : {INPUT_BASE}")
    print(f"  OutDir     : {OUT_DIR}")

    OUT_DIR.mkdir(parents=True, exist_ok=True)

    all_tier_sets:       dict = {}
    all_tier_filter_maps: dict = {}

    for tier in TIERS:
        print(f"\n-- Tier: {tier} --")
        sets, filter_maps = load_tier_sets(tier)
        all_tier_sets[tier]        = sets
        all_tier_filter_maps[tier] = filter_maps
        write_union(sets, filter_maps, OUT_DIR / f"{tier}_variant_union.tsv")
        write_intersection_3way(sets, filter_maps, OUT_DIR / f"{tier}_variant_intersection_3way.tsv")
        write_pairwise(sets, OUT_DIR / f"{tier}_variant_pairwise_overlap.tsv")

    print("\n-- New outputs --")
    write_variant_overlap_summary(
        all_tier_sets,
        OUT_DIR / "variant_overlap_summary.tsv",
    )
    write_coding_loose_variant_overlap_sets(
        all_tier_sets["coding_loose"],
        all_tier_filter_maps["coding_loose"],
        OUT_DIR / "coding_loose_variant_overlap_sets.tsv",
    )

    print("\nDone.")


if __name__ == "__main__":
    main()
