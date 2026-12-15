#!/usr/bin/env python3

# Reshape grouped plate summaries for side-by-side genotype comparisons.

import argparse
from pathlib import Path
import pandas as pd


def load_and_combine(files):
    dfs = [pd.read_csv(f) for f in files]
    df = pd.concat(dfs, ignore_index=True)

    if "group" not in df.columns:
        df = df.rename(columns={df.columns[0]: "group"})

    mean_col_candidates = [c for c in df.columns if "mean" in c.lower()]
    if not mean_col_candidates:
        raise ValueError("Could not find a mean column.")
    mean_col = mean_col_candidates[0]

    # The upstream script joins genotype and condition with an underscore.
    parts = df["group"].astype(str).str.split("_", n=1, expand=True)
    if parts.shape[1] != 2:
        raise ValueError(
            "Could not split 'group' into genotype and condition using the first underscore."
        )

    df["genotype"] = parts[0]
    df["condition"] = parts[1]
    return df, mean_col


def apply_order(df, genotype_order=None, condition_order=None):
    if genotype_order:
        existing = [g for g in genotype_order if g in df.columns]
        remaining = [g for g in df.columns if g not in existing]
        df = df[existing + remaining]

    if condition_order:
        existing = [c for c in condition_order if c in df.index]
        remaining = [c for c in df.index if c not in existing]
        df = df.loc[existing + remaining]

    return df


def build_pivots(df, mean_col, wt_label="WT"):
    # Average the group means across input rows, giving each row equal weight.
    raw_pivot = df.pivot_table(
        index="condition",
        columns="genotype",
        values=mean_col,
        aggfunc="mean",
    )

    # Build a separate wild-type reference for each treatment.
    wt_rows = df[df["genotype"].astype(str).str.lower() == wt_label.lower()].copy()
    wt_map = wt_rows.groupby("condition")[mean_col].mean().to_dict()

    df = df.copy()
    df["relative_to_WT"] = df.apply(
        lambda row: row[mean_col] / wt_map[row["condition"]]
        if row["condition"] in wt_map
        and pd.notna(wt_map[row["condition"]])
        and wt_map[row["condition"]] != 0
        else pd.NA,
        axis=1,
    )

    norm_pivot = df.pivot_table(
        index="condition",
        columns="genotype",
        values="relative_to_WT",
        aggfunc="mean",
    )

    return raw_pivot, norm_pivot


def main():
    parser = argparse.ArgumentParser(
        description="Combine grouped CSVs and output raw + WT-normalized pivot tables with optional ordering."
    )
    parser.add_argument("csv_files", nargs="+")
    parser.add_argument("--output-dir", default=".")
    parser.add_argument("--prefix", default="combined")
    parser.add_argument("--wt-label", default="WT")

    parser.add_argument(
        "--genotype-order",
        nargs="+",
        help="Optional ordered list of genotypes"
    )
    parser.add_argument(
        "--condition-order",
        nargs="+",
        help="Optional ordered list of conditions"
    )

    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    df, mean_col = load_and_combine(args.csv_files)
    raw_pivot, norm_pivot = build_pivots(df, mean_col, wt_label=args.wt_label)

    raw_pivot = apply_order(raw_pivot, args.genotype_order, args.condition_order)
    norm_pivot = apply_order(norm_pivot, args.genotype_order, args.condition_order)

    raw_path = output_dir / f"{args.prefix}_raw_mean_pivot.csv"
    norm_path = output_dir / f"{args.prefix}_normalized_to_WT_pivot.csv"

    raw_pivot.to_csv(raw_path)
    norm_pivot.to_csv(norm_path)

    print(f"Wrote raw pivot table to: {raw_path}")
    print(f"Wrote WT-normalized pivot table to: {norm_path}")


if __name__ == "__main__":
    main()
