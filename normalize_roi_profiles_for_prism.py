#!/usr/bin/env python3
"""
Normalize FIJI/ImageJ line-profile CSV files for GraphPad Prism.

Input:  a folder of CSV files with columns like Distance_(microns),Gray_Value
Output: Prism-ready CSV files with common normalized X values.

Default normalization:
- X axis: 0 to 100% of each flagellum length
- Y axis: min-max normalized within each ROI, so min=0 and max=1
- Profiles are interpolated onto common X values so Prism can overlay them.
"""

import argparse
import csv
import math
from pathlib import Path
from statistics import mean, stdev


def parse_args():
    p = argparse.ArgumentParser(description="Normalize FIJI ROI intensity profiles for Prism.")
    p.add_argument("input_dir", help="Folder containing ROI profile CSV files")
    p.add_argument("-o", "--output_dir", default=None, help="Output folder. Default: input_dir/prism_normalized")
    p.add_argument("--points", type=int, default=101, help="Number of common X points. Default: 101 gives 0,1,2,...100%%")
    p.add_argument("--reverse", choices=["none", "all", "min_to_max"], default="none",
                   help="Reverse profile orientation: none, all, or min_to_max. min_to_max flips if the endpoint intensity is lower than the startpoint.")
    p.add_argument("--pattern", default="*.csv", help="Input filename pattern. Default: *.csv")
    return p.parse_args()


def read_profile(path):
    rows = []
    with path.open("r", newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames is None or len(reader.fieldnames) < 2:
            raise ValueError("CSV needs at least two columns: distance and intensity")
        # Try to identify columns robustly.
        names = reader.fieldnames
        distance_col = None
        intensity_col = None
        for name in names:
            low = name.lower()
            if distance_col is None and ("distance" in low or "micron" in low or "um" in low):
                distance_col = name
            if intensity_col is None and ("gray" in low or "intensity" in low or "value" in low):
                intensity_col = name
        if distance_col is None:
            distance_col = names[0]
        if intensity_col is None:
            intensity_col = names[1]

        for r in reader:
            if not r:
                continue
            try:
                x = float(r[distance_col])
                y = float(r[intensity_col])
            except (ValueError, TypeError, KeyError):
                continue
            if math.isfinite(x) and math.isfinite(y):
                rows.append((x, y))

    if len(rows) < 2:
        raise ValueError("Need at least two numeric data rows")

    rows.sort(key=lambda t: t[0])
    return rows


# Orientation is optional because the input profiles may already run in the same direction.
def maybe_reverse(rows, mode):
    if mode == "all":
        x0 = rows[0][0]
        xmax = rows[-1][0]
        rev = [(xmax - (x - x0), y) for x, y in reversed(rows)]
        rev.sort(key=lambda t: t[0])
        return rev
    if mode == "min_to_max" and rows[-1][1] < rows[0][1]:
        x0 = rows[0][0]
        xmax = rows[-1][0]
        rev = [(xmax - (x - x0), y) for x, y in reversed(rows)]
        rev.sort(key=lambda t: t[0])
        return rev
    return rows


def normalize_profile(rows):
    x0 = rows[0][0]
    length = rows[-1][0] - x0
    if length <= 0:
        raise ValueError("Flagellum length must be > 0")

    y_values = [y for _, y in rows]
    ymin = min(y_values)
    ymax = max(y_values)
    # Each ROI uses its own intensity range. A flat profile is represented by zeros.
    yrange = ymax - ymin

    norm = []
    for x, y in rows:
        xn = 100.0 * (x - x0) / length
        yn = 0.0 if yrange == 0 else (y - ymin) / yrange
        norm.append((xn, yn))
    return norm, length, ymin, ymax


def interpolate(norm_rows, x_common):
    xs = [x for x, _ in norm_rows]
    ys = [y for _, y in norm_rows]
    out = []
    # Advance through the sorted input coordinates as the common grid increases.
    j = 0
    for x in x_common:
        if x <= xs[0]:
            out.append(ys[0])
            continue
        if x >= xs[-1]:
            out.append(ys[-1])
            continue
        while j < len(xs) - 2 and xs[j + 1] < x:
            j += 1
        x1, x2 = xs[j], xs[j + 1]
        y1, y2 = ys[j], ys[j + 1]
        if x2 == x1:
            out.append(y1)
        else:
            frac = (x - x1) / (x2 - x1)
            out.append(y1 + frac * (y2 - y1))
    return out


def write_csv(path, header, rows):
    with path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)


def main():
    args = parse_args()
    input_dir = Path(args.input_dir).expanduser().resolve()
    output_dir = Path(args.output_dir).expanduser().resolve() if args.output_dir else input_dir / "prism_normalized"
    output_dir.mkdir(parents=True, exist_ok=True)

    csv_files = sorted([p for p in input_dir.glob(args.pattern) if p.is_file()])
    csv_files = [p for p in csv_files if p.resolve() != (output_dir / p.name).resolve()]
    if not csv_files:
        raise SystemExit(f"No CSV files found in {input_dir} matching {args.pattern}")

    if args.points < 2:
        raise SystemExit("--points must be at least 2")
    x_common = [100.0 * i / (args.points - 1) for i in range(args.points)]

    profiles = []
    metadata_rows = []
    long_rows = []

    for path in csv_files:
        try:
            raw = read_profile(path)
            raw = maybe_reverse(raw, args.reverse)
            norm, length, ymin, ymax = normalize_profile(raw)
            y_interp = interpolate(norm, x_common)
            name = path.stem
            profiles.append((name, y_interp))
            metadata_rows.append([name, f"{length:.6g}", len(raw), f"{ymin:.6g}", f"{ymax:.6g}"])
            for x, y in zip(x_common, y_interp):
                long_rows.append([name, f"{x:.6g}", f"{y:.8g}"])
        except Exception as e:
            metadata_rows.append([path.stem, "ERROR", "", "", str(e)])

    if not profiles:
        raise SystemExit("No profiles could be processed. Check metadata.csv for errors.")

    # Prism XY format: one shared X column and one Y column per ROI.
    wide_header = ["Normalized_Position_%"] + [name for name, _ in profiles]
    wide_rows = []
    for idx, x in enumerate(x_common):
        wide_rows.append([f"{x:.6g}"] + [f"{prof[idx]:.8g}" for _, prof in profiles])
    write_csv(output_dir / "prism_xy_normalized_profiles.csv", wide_header, wide_rows)

    # Long/tidy format, useful for R/Python or some Prism imports.
    write_csv(output_dir / "long_normalized_profiles.csv", ["ROI", "Normalized_Position_%", "Normalized_Intensity_0_to_1"], long_rows)

    # Mean/SD/SEM across profiles at each normalized position.
    summary_rows = []
    n = len(profiles)
    for idx, x in enumerate(x_common):
        vals = [prof[idx] for _, prof in profiles]
        m = mean(vals)
        sd = stdev(vals) if n > 1 else 0.0
        sem = sd / math.sqrt(n) if n > 1 else 0.0
        summary_rows.append([f"{x:.6g}", n, f"{m:.8g}", f"{sd:.8g}", f"{sem:.8g}"])
    write_csv(output_dir / "summary_mean_sd_sem.csv", ["Normalized_Position_%", "N", "Mean", "SD", "SEM"], summary_rows)

    write_csv(output_dir / "metadata.csv", ["ROI", "Length_microns", "Original_points", "Original_min_intensity", "Original_max_intensity"], metadata_rows)

    print(f"Processed {len(profiles)} profile(s).")
    print(f"Output folder: {output_dir}")
    print("Main Prism file: prism_xy_normalized_profiles.csv")


if __name__ == "__main__":
    main()
