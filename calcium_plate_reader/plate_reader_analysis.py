#!/usr/bin/env python3

# Convert kinetics exports and a condition map into well and group summaries.

import argparse
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd

WELL_RE = re.compile(r'^[A-H](?:[1-9]|1[0-2])$')
TIME_RE = re.compile(r'^\d{2}:\d{2}:\d{2}$')


def find_data_header_row(raw: pd.DataFrame) -> int:
    """Find the actual kinetics table header row, not metadata rows that also contain 'Time'."""
    for i, row in raw.iterrows():
        values = [str(x).strip() for x in row.tolist() if pd.notna(x)]
        if "Time" not in values:
            continue
        well_count = sum(bool(WELL_RE.match(v)) for v in values)
        if well_count >= 12 and "A1" in values:
            return i
    raise ValueError(
        "Could not find the plate data header row. Expected a row containing 'Time' and well IDs like A1, A2, ..."
    )


def load_plate_reader_table(xlsx_path: str, sheet_name: str | None = None) -> pd.DataFrame:
    try:
        raw = pd.read_excel(xlsx_path, sheet_name=sheet_name if sheet_name else 0, header=None)
    except ImportError as e:
        raise ImportError(
            "Reading .xlsx files requires 'openpyxl'. Install it with:\n"
            "  conda install openpyxl\n"
            "or\n"
            "  pip install openpyxl"
        ) from e

    header_row = find_data_header_row(raw)
    df = raw.iloc[header_row:].reset_index(drop=True).copy()
    df.columns = [str(x).strip() if pd.notna(x) else "" for x in df.iloc[0].tolist()]
    df = df.iloc[1:].reset_index(drop=True)

    if "Time" not in df.columns:
        raise ValueError("Parsed data table does not contain a 'Time' column.")

    # Keep only kinetics rows: they start with hh:mm:ss in the Time column.
    time_mask = df["Time"].astype(str).str.fullmatch(TIME_RE)
    df = df.loc[time_mask].copy().reset_index(drop=True)
    if df.empty:
        raise ValueError("No time-course rows were found below the plate data header row.")

    # Keep only Time + valid well columns in plate order.
    ordered_wells = []
    for row in "ABCDEFGH":
        for col in range(1, 13):
            ordered_wells.append(f"{row}{col}")
    keep_cols = ["Time"] + [c for c in df.columns if c in ordered_wells]
    df = df[keep_cols].copy()

    # Convert well columns to numeric.
    for col in df.columns:
        if col != "Time":
            df[col] = pd.to_numeric(df[col], errors="coerce")

    return df


def parse_conditions_csv(path: str) -> pd.DataFrame:
    """Support either:
    1) a two-column CSV with columns like well, condition
    2) a plate-layout CSV with rows A-H and columns 1-12
    """
    cond = pd.read_csv(path)
    cond.columns = [str(c).strip() for c in cond.columns]

    lowered = {c.lower(): c for c in cond.columns}
    if "well" in lowered and "condition" in lowered:
        out = cond[[lowered["well"], lowered["condition"]]].copy()
        out.columns = ["well", "condition"]
        out["well"] = out["well"].astype(str).str.strip()
        out["condition"] = out["condition"].astype(str).str.strip()
        return out

    first_col = cond.columns[0]
    row_labels = cond[first_col].astype(str).str.strip()
    if set(row_labels.dropna()) >= set(list("ABCDEFGH")):
        records = []
        for _, row in cond.iterrows():
            row_letter = str(row[first_col]).strip()
            if row_letter not in list("ABCDEFGH"):
                continue
            for col_num in range(1, 13):
                col_name = str(col_num)
                if col_name not in cond.columns:
                    continue
                well = f"{row_letter}{col_num}"
                value = row[col_name]
                condition = "" if pd.isna(value) else str(value).strip()
                records.append({"well": well, "condition": condition})
        out = pd.DataFrame(records)
        if out.empty:
            raise ValueError("Condition layout CSV was recognized as a plate map, but no well conditions could be parsed.")
        return out

    raise ValueError(
        "Could not parse conditions CSV. Use either a two-column file with 'well' and 'condition', "
        "or a plate-layout CSV with row labels A-H and columns 1-12."
    )


def parse_well(well: str):
    m = re.match(r"^([A-H])(\d{1,2})$", str(well).strip())
    if not m:
        return None, None
    return m.group(1), int(m.group(2))


def assign_genotypes(wells, genotypes, columns_per_genotype):
    assignments = {}
    for well in wells:
        _, col = parse_well(well)
        if col is None:
            assignments[well] = np.nan
            continue
        # Wells in the same column block share a genotype across all plate rows.
        idx = (col - 1) // columns_per_genotype
        assignments[well] = genotypes[idx] if 0 <= idx < len(genotypes) else np.nan
    return assignments


def compute_metrics(df: pd.DataFrame, baseline_points: int, ignore_points: int) -> pd.DataFrame:
    results = []
    time_values = df["Time"].astype(str).tolist()
    wells = [c for c in df.columns if c != "Time"]

    for well in wells:
        values = pd.to_numeric(df[well], errors="coerce")
        n_points = len(values)
        baseline_slice = values.iloc[:baseline_points].dropna()
        # Both windows count acquisition rows, even when an individual well has missing values.
        analysis_start = baseline_points + ignore_points

        result = {
            "well": well,
            "baseline": np.nan,
            "max_percent_increase": np.nan,
            "time_index": np.nan,
            "time": np.nan,
            "raw_value": np.nan,
            "status": "ok",
        }

        if n_points < baseline_points:
            result["status"] = f"insufficient_points_for_baseline (have {n_points}, need {baseline_points})"
            results.append(result)
            continue

        if baseline_slice.empty:
            result["status"] = "baseline_all_nan"
            results.append(result)
            continue

        baseline = baseline_slice.mean()
        result["baseline"] = baseline

        if pd.isna(baseline):
            result["status"] = "baseline_nan"
            results.append(result)
            continue

        if baseline == 0:
            result["status"] = "baseline_zero"
            results.append(result)
            continue

        if analysis_start >= n_points:
            result["status"] = f"no_points_after_baseline_and_ignore (start={analysis_start}, total={n_points})"
            results.append(result)
            continue

        analysis_values = values.iloc[analysis_start:]
        pct_change = ((analysis_values - baseline) / baseline) * 100.0
        valid_pct = pct_change.dropna()

        if valid_pct.empty:
            result["status"] = "no_valid_analysis_points"
            results.append(result)
            continue

        # This is a peak-response metric. The final time point is not selected separately.
        max_idx = valid_pct.idxmax()
        result["max_percent_increase"] = float(valid_pct.loc[max_idx])
        result["time_index"] = int(max_idx)
        result["time"] = time_values[max_idx] if 0 <= max_idx < len(time_values) else np.nan
        result["raw_value"] = float(values.loc[max_idx]) if pd.notna(values.loc[max_idx]) else np.nan
        results.append(result)

    return pd.DataFrame(results)


def build_grouped_output(metrics: pd.DataFrame) -> pd.DataFrame:
    valid = metrics.dropna(subset=["genotype", "condition"]).copy()
    valid["group"] = valid["genotype"].astype(str) + "_" + valid["condition"].astype(str)

    groups = []
    for group_name in sorted(valid["group"].unique()):
        sub = valid.loc[valid["group"] == group_name, ["well", "max_percent_increase"]].copy()
        sub = sub.sort_values("well", key=lambda s: s.map(lambda w: (parse_well(w)[0], parse_well(w)[1]) if parse_well(w)[0] is not None else ("Z", 99)))
        row = {"group": group_name}
        vals = sub["max_percent_increase"].tolist()
        for i, val in enumerate(vals, start=1):
            row[f"replicate_{i}"] = val
        row["mean"] = float(pd.Series(vals, dtype="float64").mean()) if vals else np.nan
        groups.append(row)

    return pd.DataFrame(groups)


def main():
    parser = argparse.ArgumentParser(description="Analyze fluorescence plate reader time-course data.")
    parser.add_argument("--xlsx", required=True, help="Plate reader export .xlsx file")
    parser.add_argument("--conditions", required=True, help="CSV of well condition labels")
    parser.add_argument("--genotypes", nargs="+", required=True, help="Genotypes assigned by column blocks")
    parser.add_argument("--output-dir", default=".", help="Directory for output CSV files")
    parser.add_argument("--prefix", default="output", help="Prefix for output filenames")
    parser.add_argument(
        "--columns-per-genotype",
        type=int,
        default=None,
        help="Columns per genotype. Default: automatically 12 / number of genotypes if evenly divisible.",
    )
    parser.add_argument("--baseline-points", type=int, default=7, help="Number of initial points used for baseline")
    parser.add_argument("--ignore-points", type=int, default=7, help="Number of points to skip after baseline")
    parser.add_argument("--sheet", default=None, help="Optional Excel sheet name")
    args = parser.parse_args()

    if args.columns_per_genotype is None:
        if 12 % len(args.genotypes) != 0:
            raise ValueError(
                f"Number of genotypes ({len(args.genotypes)}) does not evenly divide 12 columns. "
                "Please specify --columns-per-genotype manually."
            )
        columns_per_genotype = 12 // len(args.genotypes)
    else:
        columns_per_genotype = args.columns_per_genotype

    data = load_plate_reader_table(args.xlsx, args.sheet)
    metrics = compute_metrics(data, args.baseline_points, args.ignore_points)

    conditions = parse_conditions_csv(args.conditions)
    condition_map = dict(zip(conditions["well"], conditions["condition"]))
    genotype_map = assign_genotypes(metrics["well"].tolist(), args.genotypes, columns_per_genotype)

    metrics["condition"] = metrics["well"].map(condition_map)
    metrics["genotype"] = metrics["well"].map(genotype_map)

    # Plate order sorting for per-well output.
    metrics["_sort"] = metrics["well"].map(lambda w: (parse_well(w)[0], parse_well(w)[1]))
    metrics = metrics.sort_values("_sort").drop(columns=["_sort"]).reset_index(drop=True)

    # The grouped replicate columns represent wells within this plate.
    grouped = build_grouped_output(metrics)

    os.makedirs(args.output_dir, exist_ok=True)
    out1 = Path(args.output_dir) / f"{args.prefix}_well_summary.csv"
    out2 = Path(args.output_dir) / f"{args.prefix}_grouped_by_genotype_treatment.csv"

    metrics.to_csv(out1, index=False)
    grouped.to_csv(out2, index=False)

    print(f"Wrote: {out1}")
    print(f"Wrote: {out2}")


if __name__ == "__main__":
    main()
