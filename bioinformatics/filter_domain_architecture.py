#!/usr/bin/env python3

"""
filter_domain_architecture.py

Filter proteins by domain architecture using local HMMER/hmmsearch.

Keeps proteins that:
  1. Have exactly one target-domain hit with HMM coverage >= target_min_coverage.
  2. Have at least one accessory-domain hit N-terminal to that target-domain hit.
  3. Do not have multiple "complete" target-domain hits.

Outputs:
  - kept FASTA
  - kept CSV, including taxon column
  - cut CSV, including taxon column and cut reasons
  - all target HMMER hits CSV
  - all accessory HMMER hits CSV
  - HMMER domtblout/stdout/stderr logs
  - summary text file

Example:
  python filter_domain_architecture.py \
    --fasta PF00520_PF12796_candidates.fasta \
    --target-hmm PF00520.hmm \
    --accessory-hmm PF12796.hmm \
    --target-min-coverage 0.5 \
    --accessory-min-coverage 0.0 \
    --output-dir PF12796_Nterm_PF00520_filtered
"""

import os
import re
import argparse
import subprocess
import pandas as pd


def fasta_header_to_id(header):
    """
    HMMER reports sequence IDs as the first whitespace-separated
    field after '>'.
    """
    return header[1:].split()[0]


def extract_taxon_from_protein_id(protein_id):
    """
    Extract taxon from protein IDs containing a pattern like:
        EP00004_Rigifila_ramosa

    Returns:
        EP00004_Rigifila_ramosa

    This returns the EP accession plus the first two underscore-separated
    scientific-name fields. For example:
        EP00004_Rigifila_ramosa_gene123 -> EP00004_Rigifila_ramosa
    """
    match = re.search(r"(EP\d+_[A-Za-z]+_[A-Za-z]+)", protein_id)

    if match:
        return match.group(1)

    return None


def wrap_sequence(seq, width=60):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def read_fasta_as_dict(fasta_file):
    """
    Returns:
        protein_id -> {
            "header": full FASTA header,
            "sequence": sequence as continuous string,
            "record": full FASTA record
        }
    """
    records = {}

    current_header = None
    current_seq = []

    with open(fasta_file) as f:
        for line in f:
            line = line.rstrip("\n")

            if line.startswith(">"):
                if current_header is not None:
                    protein_id = fasta_header_to_id(current_header)
                    sequence = "".join(current_seq)
                    records[protein_id] = {
                        "header": current_header,
                        "sequence": sequence,
                        "record": current_header + "\n" + wrap_sequence(sequence)
                    }

                current_header = line
                current_seq = []
            else:
                current_seq.append(line.strip())

    if current_header is not None:
        protein_id = fasta_header_to_id(current_header)
        sequence = "".join(current_seq)
        records[protein_id] = {
            "header": current_header,
            "sequence": sequence,
            "record": current_header + "\n" + wrap_sequence(sequence)
        }

    return records


def write_fasta(records, output_fasta):
    with open(output_fasta, "w") as out:
        for record in records:
            out.write(record.rstrip() + "\n")


def infer_domain_name(hmm_file):
    """
    Uses the HMM filename stem as the domain name.
    Example:
        /path/to/PF00520.hmm -> PF00520
    """
    return os.path.splitext(os.path.basename(hmm_file))[0]


def run_hmmsearch(hmm_file, fasta_file, domtblout_file, stdout_file, stderr_file):
    """
    Runs hmmsearch with --domtblout.
    """
    with open(stdout_file, "w") as stdout_fd, open(stderr_file, "w") as stderr_fd:
        subprocess.run(
            [
                "hmmsearch",
                "--domtblout", domtblout_file,
                hmm_file,
                fasta_file
            ],
            stdout=stdout_fd,
            stderr=stderr_fd,
            text=True,
            check=True
        )


def parse_domtblout(domtblout_file, domain_label):
    """
    Parse HMMER --domtblout output.

    Coordinates:
        ali_from / ali_to are protein-sequence coordinates.
        hmm_from / hmm_to are HMM-profile coordinates.
        HMMER coordinates are 1-based inclusive.
    """
    rows = []

    with open(domtblout_file) as f:
        for line in f:
            if line.startswith("#"):
                continue

            parts = line.strip().split(maxsplit=22)

            if len(parts) < 23:
                continue

            query_length = int(parts[5])
            hmm_from = int(parts[15])
            hmm_to = int(parts[16])

            hmm_coverage = (hmm_to - hmm_from + 1) / query_length

            row = {
                "domain_label": domain_label,
                "target_name": parts[0],
                "target_accession": parts[1],
                "target_length": int(parts[2]),
                "query_name": parts[3],
                "query_accession": parts[4],
                "query_length": query_length,
                "full_sequence_evalue": float(parts[6]),
                "full_sequence_score": float(parts[7]),
                "full_sequence_bias": float(parts[8]),
                "domain_number": int(parts[9]),
                "domain_count": int(parts[10]),
                "domain_c_evalue": float(parts[11]),
                "domain_i_evalue": float(parts[12]),
                "domain_score": float(parts[13]),
                "domain_bias": float(parts[14]),
                "hmm_from": hmm_from,
                "hmm_to": hmm_to,
                "ali_from": int(parts[17]),
                "ali_to": int(parts[18]),
                "env_from": int(parts[19]),
                "env_to": int(parts[20]),
                "acc": float(parts[21]),
                "hmm_coverage": hmm_coverage,
                "description": parts[22]
            }

            rows.append(row)

    return pd.DataFrame(rows)


def summarize_hit(hit, prefix):
    """
    Convert one HMMER hit row into prefixed summary fields.
    """
    if hit is None:
        return {
            f"{prefix}_ali_from": None,
            f"{prefix}_ali_to": None,
            f"{prefix}_hmm_from": None,
            f"{prefix}_hmm_to": None,
            f"{prefix}_hmm_coverage": None,
            f"{prefix}_score": None,
            f"{prefix}_i_evalue": None
        }

    return {
        f"{prefix}_ali_from": int(hit["ali_from"]),
        f"{prefix}_ali_to": int(hit["ali_to"]),
        f"{prefix}_hmm_from": int(hit["hmm_from"]),
        f"{prefix}_hmm_to": int(hit["hmm_to"]),
        f"{prefix}_hmm_coverage": float(hit["hmm_coverage"]),
        f"{prefix}_score": float(hit["domain_score"]),
        f"{prefix}_i_evalue": float(hit["domain_i_evalue"])
    }


def best_hit(df):
    """
    Pick the best hit by:
      1. highest domain score
      2. lowest independent E-value
      3. highest HMM coverage
    """
    if df.empty:
        return None

    return (
        df.sort_values(
            by=["domain_score", "domain_i_evalue", "hmm_coverage"],
            ascending=[False, True, False]
        )
        .iloc[0]
    )


def filter_domain_architecture(
    fasta_file,
    target_hmm,
    accessory_hmm,
    output_dir,
    target_name=None,
    accessory_name=None,
    target_min_coverage=0.5,
    accessory_min_coverage=0.0
):
    if target_name is None:
        target_name = infer_domain_name(target_hmm)

    if accessory_name is None:
        accessory_name = infer_domain_name(accessory_hmm)

    if not os.path.exists(fasta_file):
        raise FileNotFoundError(f"Input FASTA not found: {fasta_file}")

    if not os.path.exists(target_hmm):
        raise FileNotFoundError(f"Target HMM not found: {target_hmm}")

    if not os.path.exists(accessory_hmm):
        raise FileNotFoundError(f"Accessory HMM not found: {accessory_hmm}")

    os.makedirs(output_dir, exist_ok=True)

    fasta_base = os.path.splitext(os.path.basename(fasta_file))[0]
    prefix = f"{fasta_base}_{accessory_name}_Nterm_{target_name}_singleTarget"

    target_domtblout = os.path.join(output_dir, f"{prefix}_{target_name}.domtblout")
    target_stdout = os.path.join(output_dir, f"{prefix}_{target_name}.hmmsearch.out")
    target_stderr = os.path.join(output_dir, f"{prefix}_{target_name}.hmmsearch.err")

    accessory_domtblout = os.path.join(output_dir, f"{prefix}_{accessory_name}.domtblout")
    accessory_stdout = os.path.join(output_dir, f"{prefix}_{accessory_name}.hmmsearch.out")
    accessory_stderr = os.path.join(output_dir, f"{prefix}_{accessory_name}.hmmsearch.err")

    kept_fasta = os.path.join(output_dir, f"{prefix}_kept.fasta")
    kept_csv = os.path.join(output_dir, f"{prefix}_kept.csv")
    cut_csv = os.path.join(output_dir, f"{prefix}_cut.csv")
    all_target_hits_csv = os.path.join(output_dir, f"{prefix}_{target_name}_all_hits.csv")
    all_accessory_hits_csv = os.path.join(output_dir, f"{prefix}_{accessory_name}_all_hits.csv")
    summary_file = os.path.join(output_dir, f"{prefix}_summary.txt")

    print(f"Running hmmsearch for target domain: {target_name}")
    run_hmmsearch(
        hmm_file=target_hmm,
        fasta_file=fasta_file,
        domtblout_file=target_domtblout,
        stdout_file=target_stdout,
        stderr_file=target_stderr
    )

    print(f"Running hmmsearch for accessory domain: {accessory_name}")
    run_hmmsearch(
        hmm_file=accessory_hmm,
        fasta_file=fasta_file,
        domtblout_file=accessory_domtblout,
        stdout_file=accessory_stdout,
        stderr_file=accessory_stderr
    )

    fasta_records = read_fasta_as_dict(fasta_file)
    protein_ids = list(fasta_records.keys())

    target_hits_df = parse_domtblout(target_domtblout, target_name)
    accessory_hits_df = parse_domtblout(accessory_domtblout, accessory_name)

    target_hits_df.to_csv(all_target_hits_csv, index=False)
    accessory_hits_df.to_csv(all_accessory_hits_csv, index=False)

    kept_rows = []
    cut_rows = []
    kept_records = []

    for protein_id in protein_ids:
        taxon = extract_taxon_from_protein_id(protein_id)

        protein_target_hits = target_hits_df[
            target_hits_df["target_name"] == protein_id
        ].copy()

        protein_accessory_hits = accessory_hits_df[
            accessory_hits_df["target_name"] == protein_id
        ].copy()

        # Only coverage-qualified target hits count toward the single-target rule.
        complete_target_hits = protein_target_hits[
            protein_target_hits["hmm_coverage"] >= target_min_coverage
        ].copy()

        accessory_hits_passing_cov = protein_accessory_hits[
            protein_accessory_hits["hmm_coverage"] >= accessory_min_coverage
        ].copy()

        reasons_cut = []

        if len(complete_target_hits) == 0:
            reasons_cut.append("no_complete_target_domain")

        if len(complete_target_hits) > 1:
            reasons_cut.append("multiple_complete_target_domains")

        selected_target_hit = None
        nterm_accessory_hits = pd.DataFrame()

        if len(complete_target_hits) == 1:
            selected_target_hit = complete_target_hits.iloc[0]

            target_start = int(selected_target_hit["ali_from"])

            # Accessory domain must be fully N-terminal to the selected target domain.
            # That means accessory ali_to < target ali_from.
            nterm_accessory_hits = accessory_hits_passing_cov[
                accessory_hits_passing_cov["ali_to"] < target_start
            ].copy()

            if nterm_accessory_hits.empty:
                reasons_cut.append("no_N_terminal_accessory_domain")

        else:
            # If there is no valid single target hit, still select a best target hit
            # for reporting if any target hit exists.
            selected_target_hit = best_hit(protein_target_hits)

        selected_accessory_hit = best_hit(nterm_accessory_hits)

        base_row = {
            "taxon": taxon,
            "protein_id": protein_id,
            "protein_length": len(fasta_records[protein_id]["sequence"]),
            "n_target_hits_total": len(protein_target_hits),
            "n_complete_target_hits": len(complete_target_hits),
            "n_accessory_hits_total": len(protein_accessory_hits),
            "n_accessory_hits_passing_coverage": len(accessory_hits_passing_cov),
            "n_N_terminal_accessory_hits": len(nterm_accessory_hits),
            "target_domain": target_name,
            "accessory_domain": accessory_name,
            "target_min_coverage": target_min_coverage,
            "accessory_min_coverage": accessory_min_coverage
        }

        # Record representative domains for inspection alongside the full hit tables.
        base_row.update(summarize_hit(selected_target_hit, "selected_target"))
        base_row.update(summarize_hit(selected_accessory_hit, "selected_accessory"))

        if reasons_cut:
            cut_row = base_row.copy()
            cut_row["cut_reasons"] = ";".join(reasons_cut)
            cut_rows.append(cut_row)
        else:
            kept_row = base_row.copy()
            kept_row["cut_reasons"] = ""
            kept_rows.append(kept_row)
            kept_records.append(fasta_records[protein_id]["record"])

    kept_df = pd.DataFrame(kept_rows)
    cut_df = pd.DataFrame(cut_rows)

    kept_df.to_csv(kept_csv, index=False)
    cut_df.to_csv(cut_csv, index=False)
    write_fasta(kept_records, kept_fasta)

    n_input = len(protein_ids)
    n_kept = len(kept_df)
    n_cut = len(cut_df)

    cut_reason_counts = {}

    if not cut_df.empty:
        for reason_string in cut_df["cut_reasons"]:
            for reason in reason_string.split(";"):
                cut_reason_counts[reason] = cut_reason_counts.get(reason, 0) + 1

    n_missing_taxon_kept = 0
    n_missing_taxon_cut = 0

    if not kept_df.empty and "taxon" in kept_df.columns:
        n_missing_taxon_kept = kept_df["taxon"].isna().sum()

    if not cut_df.empty and "taxon" in cut_df.columns:
        n_missing_taxon_cut = cut_df["taxon"].isna().sum()

    with open(summary_file, "w") as out:
        out.write(f"input_fasta: {fasta_file}\n")
        out.write(f"target_hmm: {target_hmm}\n")
        out.write(f"accessory_hmm: {accessory_hmm}\n")
        out.write(f"target_domain: {target_name}\n")
        out.write(f"accessory_domain: {accessory_name}\n")
        out.write(f"target_min_coverage: {target_min_coverage}\n")
        out.write(f"accessory_min_coverage: {accessory_min_coverage}\n")
        out.write("\n")
        out.write(f"input_proteins: {n_input}\n")
        out.write(f"kept_proteins: {n_kept}\n")
        out.write(f"cut_proteins: {n_cut}\n")
        out.write(f"kept_rows_missing_taxon: {n_missing_taxon_kept}\n")
        out.write(f"cut_rows_missing_taxon: {n_missing_taxon_cut}\n")
        out.write("\n")
        out.write("cut_reason_counts:\n")

        for reason, count in sorted(cut_reason_counts.items()):
            out.write(f"{reason}: {count}\n")

        out.write("\n")
        out.write(f"kept_fasta: {kept_fasta}\n")
        out.write(f"kept_csv: {kept_csv}\n")
        out.write(f"cut_csv: {cut_csv}\n")
        out.write(f"all_target_hits_csv: {all_target_hits_csv}\n")
        out.write(f"all_accessory_hits_csv: {all_accessory_hits_csv}\n")
        out.write(f"target_domtblout: {target_domtblout}\n")
        out.write(f"accessory_domtblout: {accessory_domtblout}\n")
        out.write(f"target_stdout: {target_stdout}\n")
        out.write(f"target_stderr: {target_stderr}\n")
        out.write(f"accessory_stdout: {accessory_stdout}\n")
        out.write(f"accessory_stderr: {accessory_stderr}\n")

    stats = {
        "input_fasta": fasta_file,
        "target_domain": target_name,
        "accessory_domain": accessory_name,
        "target_min_coverage": target_min_coverage,
        "accessory_min_coverage": accessory_min_coverage,
        "input_proteins": n_input,
        "kept_proteins": n_kept,
        "cut_proteins": n_cut,
        "kept_rows_missing_taxon": n_missing_taxon_kept,
        "cut_rows_missing_taxon": n_missing_taxon_cut,
        "cut_reason_counts": cut_reason_counts,
        "kept_fasta": kept_fasta,
        "kept_csv": kept_csv,
        "cut_csv": cut_csv,
        "all_target_hits_csv": all_target_hits_csv,
        "all_accessory_hits_csv": all_accessory_hits_csv,
        "summary_file": summary_file,
        "target_domtblout": target_domtblout,
        "accessory_domtblout": accessory_domtblout,
        "target_stdout": target_stdout,
        "target_stderr": target_stderr,
        "accessory_stdout": accessory_stdout,
        "accessory_stderr": accessory_stderr
    }

    return stats


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Filter proteins by domain architecture. Keeps proteins with at least "
            "one accessory-domain hit N-terminal to the target domain, while removing "
            "proteins with multiple complete target-domain hits. The kept/cut CSVs "
            "include a taxon column parsed from EP-number scientific-name protein IDs."
        )
    )

    parser.add_argument(
        "-f",
        "--fasta",
        required=True,
        help="Input protein FASTA file."
    )

    parser.add_argument(
        "--target-hmm",
        required=True,
        help="Target-domain HMM profile, e.g. PF00520.hmm."
    )

    parser.add_argument(
        "--accessory-hmm",
        required=True,
        help="Accessory-domain HMM profile, e.g. PF12796.hmm."
    )

    parser.add_argument(
        "--target-name",
        default=None,
        help="Optional target-domain name. Default: inferred from target HMM filename."
    )

    parser.add_argument(
        "--accessory-name",
        default=None,
        help="Optional accessory-domain name. Default: inferred from accessory HMM filename."
    )

    parser.add_argument(
        "--target-min-coverage",
        type=float,
        default=0.5,
        help=(
            "Minimum HMM coverage for a target-domain hit to count as complete. "
            "Proteins with more than one such hit are cut. Default: 0.5."
        )
    )

    parser.add_argument(
        "--accessory-min-coverage",
        type=float,
        default=0.0,
        help=(
            "Minimum HMM coverage for accessory-domain hits to be considered. "
            "Default: 0.0, meaning any reported accessory hit is considered."
        )
    )

    parser.add_argument(
        "-o",
        "--output-dir",
        default="filtered_domain_architecture",
        help="Output directory. Default: filtered_domain_architecture."
    )

    return parser.parse_args()


def main():
    args = parse_args()

    stats = filter_domain_architecture(
        fasta_file=args.fasta,
        target_hmm=args.target_hmm,
        accessory_hmm=args.accessory_hmm,
        output_dir=args.output_dir,
        target_name=args.target_name,
        accessory_name=args.accessory_name,
        target_min_coverage=args.target_min_coverage,
        accessory_min_coverage=args.accessory_min_coverage
    )

    print()
    print("Done.")
    print()
    print("Input FASTA:", stats["input_fasta"])
    print("Target domain:", stats["target_domain"])
    print("Accessory domain:", stats["accessory_domain"])
    print("Target minimum HMM coverage:", stats["target_min_coverage"])
    print("Accessory minimum HMM coverage:", stats["accessory_min_coverage"])
    print()
    print("Input proteins:", stats["input_proteins"])
    print("Kept proteins:", stats["kept_proteins"])
    print("Cut proteins:", stats["cut_proteins"])
    print("Kept rows missing taxon:", stats["kept_rows_missing_taxon"])
    print("Cut rows missing taxon:", stats["cut_rows_missing_taxon"])
    print()
    print("Cut reason counts:")
    for reason, count in sorted(stats["cut_reason_counts"].items()):
        print(f"  {reason}: {count}")
    print()
    print("Kept FASTA:", stats["kept_fasta"])
    print("Kept CSV:", stats["kept_csv"])
    print("Cut CSV:", stats["cut_csv"])
    print("All target hits CSV:", stats["all_target_hits_csv"])
    print("All accessory hits CSV:", stats["all_accessory_hits_csv"])
    print("Summary file:", stats["summary_file"])


if __name__ == "__main__":
    main()
