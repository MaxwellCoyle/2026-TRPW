#!/usr/bin/env python3
"""
pfam_domain_svg.py

Search a protein FASTA database with a list of Pfam/HMMER .hmm profiles using
hmmsearch, then draw editable, to-scale SVG protein domain maps with color-coded
domains.

Requires: Python 3.8+ and HMMER 3.x on PATH: hmmsearch

Example:
  python pfam_domain_svg.py \
    --proteins proteins.faa \
    --hmms pfam_profiles.txt \
    --out domains.svg \
    --tsv domains.tsv \
    --cpu 8 \
    --threshold 21

The --hmms argument can be either:
  1) a text file with one .hmm path per line, or
  2) a comma-separated list of .hmm paths.
"""

from __future__ import annotations

import argparse
import html
import os
import re
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple


@dataclass
class Protein:
    name: str
    length: int
    description: str = ""


@dataclass
class DomainHit:
    protein: str
    protein_len: int
    domain: str
    accession: str
    description: str
    start: int
    end: int
    hmm_start: int
    hmm_end: int
    evalue: float
    score: float
    accuracy: float
    sequence_evalue: float
    sequence_score: float

    @property
    def span(self) -> int:
        return max(0, self.end - self.start + 1)


def die(msg: str, code: int = 1) -> None:
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(code)


def check_exe(name: str) -> None:
    if shutil.which(name) is None:
        die(f"Required executable not found on PATH: {name}")


def read_fasta_lengths(path: Path) -> Dict[str, Protein]:
    proteins: Dict[str, Protein] = {}
    current_id: Optional[str] = None
    current_desc = ""
    length = 0

    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    proteins[current_id] = Protein(current_id, length, current_desc)
                header = line[1:].strip()
                if not header:
                    die(f"Blank FASTA header in {path}")
                parts = header.split(None, 1)
                current_id = parts[0]
                current_desc = parts[1] if len(parts) > 1 else ""
                length = 0
            else:
                if current_id is None:
                    die(f"Sequence encountered before FASTA header in {path}")
                length += len(re.sub(r"\s+", "", line))

    if current_id is not None:
        proteins[current_id] = Protein(current_id, length, current_desc)

    if not proteins:
        die(f"No sequences found in {path}")
    return proteins


def parse_hmm_arg(hmms_arg: str) -> List[Path]:
    candidate = Path(hmms_arg)
    if candidate.exists() and candidate.is_file() and candidate.suffix.lower() not in {".hmm", ".hmm3"}:
        paths = []
        with candidate.open() as handle:
            for line in handle:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                paths.append(Path(line))
    else:
        paths = [Path(x.strip()) for x in hmms_arg.split(",") if x.strip()]

    if not paths:
        die("No HMM profile paths were provided")
    missing = [str(p) for p in paths if not p.exists()]
    if missing:
        die("These HMM files do not exist:\n  " + "\n  ".join(missing))
    return paths


def concatenate_hmms(hmm_paths: List[Path], out_hmm: Path) -> None:
    with out_hmm.open("wb") as out:
        for hmm in hmm_paths:
            with hmm.open("rb") as inp:
                shutil.copyfileobj(inp, out)
            out.write(b"\n")


def run(cmd: List[str], quiet: bool = False) -> None:
    if not quiet:
        print("Running:", " ".join(map(str, cmd)), file=sys.stderr)
    result = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if result.returncode != 0:
        sys.stderr.write(result.stdout)
        sys.stderr.write(result.stderr)
        die(f"Command failed with exit code {result.returncode}: {' '.join(cmd)}")


def run_hmmsearch(
    proteins: Path,
    hmm_queries: Path,
    tblout: Path,
    domtblout: Path,
    cpu: int,
    threshold: float,
    quiet: bool,
) -> None:
    # --tblout is the authoritative sequence-level result used to decide which
    # protein/profile pairs are present. --domtblout is written in parallel
    # because --tblout does not contain the coordinates required by the SVG.
    cmd = [
        "hmmsearch",
        "--cpu", str(cpu),
        "--tblout", str(tblout),
        "--domtblout", str(domtblout),
        "-o", os.devnull,
        "-T", str(threshold),
    ]
    cmd.extend([str(hmm_queries), str(proteins)])
    run(cmd, quiet=quiet)


ProfileKey = Tuple[str, str, str]


def parse_tblout(tblout: Path) -> Dict[ProfileKey, Tuple[float, float]]:
    """Return accepted (protein, HMM name, HMM accession) pairs.

    In hmmsearch --tblout, the target is the protein sequence and the query is
    the HMM profile. Every non-comment row has already passed --T.
    """
    accepted: Dict[ProfileKey, Tuple[float, float]] = {}
    with tblout.open() as handle:
        for raw in handle:
            if not raw.strip() or raw.startswith("#"):
                continue
            fields = raw.rstrip("\n").split(maxsplit=18)
            if len(fields) < 18:
                die(f"Malformed hmmsearch --tblout row: {raw.rstrip()}")
            protein = fields[0]
            hmm_name = fields[2]
            hmm_acc = fields[3] if fields[3] != "-" else ""
            sequence_evalue = float(fields[4])
            sequence_score = float(fields[5])
            key = (protein, hmm_name, hmm_acc)
            if key in accepted:
                die(f"Duplicate protein/profile row in --tblout: {protein}, {hmm_name}, {hmm_acc or '-'}")
            accepted[key] = (sequence_evalue, sequence_score)
    return accepted


def read_hmm_descriptions(hmm_paths: List[Path]) -> Dict[Tuple[str, str], str]:
    """Read NAME/ACC/DESC metadata so TSV descriptions refer to HMMs, not proteins."""
    descriptions: Dict[Tuple[str, str], str] = {}
    for path in hmm_paths:
        name = accession = description = ""
        with path.open() as handle:
            for raw in handle:
                line = raw.rstrip("\n")
                if line.startswith("NAME"):
                    name = line[4:].strip()
                elif line.startswith("ACC"):
                    accession = line[3:].strip()
                elif line.startswith("DESC"):
                    description = line[4:].strip()
                elif line.strip() == "//":
                    if not name:
                        die(f"HMM model without a NAME field in {path}")
                    key = (name, accession)
                    if key in descriptions:
                        die(f"Duplicate HMM NAME/ACC combination: {name}, {accession or '-'}")
                    descriptions[key] = description
                    name = accession = description = ""
        if name:
            die(f"HMM model in {path} is missing its terminating // line")
    return descriptions


def parse_domtblout(
    domtblout: Path,
    proteins: Dict[str, Protein],
    accepted: Dict[ProfileKey, Tuple[float, float]],
    hmm_descriptions: Dict[Tuple[str, str], str],
    min_cov: float,
) -> List[DomainHit]:
    """Read coordinates for protein/profile pairs accepted in --tblout."""
    hits: List[DomainHit] = []
    with domtblout.open() as handle:
        for raw in handle:
            if not raw.strip() or raw.startswith("#"):
                continue
            fields = raw.rstrip("\n").split(maxsplit=22)
            if len(fields) < 22:
                continue

            protein_name = fields[0]
            protein_len = int(fields[2])
            hmm_name = fields[3]
            hmm_acc = fields[4] if fields[4] != "-" else ""
            query_len = int(fields[5])
            i_evalue = float(fields[12])
            domain_score = float(fields[13])
            hmm_from = int(fields[15])
            hmm_to = int(fields[16])
            ali_from = int(fields[17])
            ali_to = int(fields[18])
            acc = float(fields[21])
            key = (protein_name, hmm_name, hmm_acc)
            if key not in accepted:
                continue
            sequence_evalue, sequence_score = accepted[key]

            start, end = sorted((ali_from, ali_to))
            hmm_start, hmm_end = sorted((hmm_from, hmm_to))
            coverage = (hmm_end - hmm_start + 1) / max(1, query_len)

            if coverage < min_cov:
                continue

            prot_len = proteins.get(protein_name, Protein(protein_name, protein_len)).length
            desc = hmm_descriptions.get((hmm_name, hmm_acc), "")
            hits.append(DomainHit(
                protein=protein_name,
                protein_len=prot_len,
                domain=hmm_name,
                accession=hmm_acc,
                description=desc,
                start=start,
                end=end,
                hmm_start=hmm_start,
                hmm_end=hmm_end,
                evalue=i_evalue,
                score=domain_score,
                accuracy=acc,
                sequence_evalue=sequence_evalue,
                sequence_score=sequence_score,
            ))
    return hits


def overlap(a: DomainHit, b: DomainHit) -> int:
    return max(0, min(a.end, b.end) - max(a.start, b.start) + 1)


def resolve_overlaps(hits: List[DomainHit], max_overlap_fraction: float) -> List[DomainHit]:
    """Keep best-scoring hits; discard lower-scoring hits that substantially overlap kept hits."""
    by_protein: Dict[str, List[DomainHit]] = {}
    for h in hits:
        by_protein.setdefault(h.protein, []).append(h)

    kept_all: List[DomainHit] = []
    for prot, phits in by_protein.items():
        kept: List[DomainHit] = []
        for h in sorted(phits, key=lambda x: (x.evalue, -x.score, x.start)):
            discard = False
            for k in kept:
                ov = overlap(h, k)
                if ov == 0:
                    continue
                frac = ov / max(1, min(h.span, k.span))
                if frac > max_overlap_fraction:
                    discard = True
                    break
            if not discard:
                kept.append(h)
        kept_all.extend(sorted(kept, key=lambda x: (x.protein, x.start, x.end)))
    return kept_all


DEFAULT_PALETTE = [
    "#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
    "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC",
    "#8CD17D", "#B6992D", "#499894", "#86BCB6", "#FABFD2",
    "#D37295", "#A0CBE8", "#FFBE7D", "#D4A6C8", "#79706E",
    "#1F77B4", "#FF7F0E", "#2CA02C", "#D62728", "#9467BD",
    "#8C564B", "#E377C2", "#7F7F7F", "#BCBD22", "#17BECF",
]


def generated_color(index: int) -> str:
    """Generate a distinct hex color for indices beyond the fixed palette.

    This intentionally does NOT hash into the palette, because hashing can make
    several different domains land on the same color. Instead, it walks around
    the hue circle using the golden-ratio conjugate and returns explicit hex
    colors that are easy for Illustrator/Inkscape/PowerPoint to edit.
    """
    if index < len(DEFAULT_PALETTE):
        return DEFAULT_PALETTE[index]

    import colorsys

    hue = ((index - len(DEFAULT_PALETTE)) * 0.618033988749895) % 1.0
    sat = 0.58
    val = 0.86
    r, g, b = colorsys.hsv_to_rgb(hue, sat, val)
    return "#{:02X}{:02X}{:02X}".format(int(r * 255), int(g * 255), int(b * 255))


def read_color_map(path: Optional[Path]) -> Dict[str, str]:
    """Read optional tab/CSV/space-delimited domain-to-color mappings.

    Accepted formats, one mapping per line:
      DomainName #RRGGBB
      DomainName,#RRGGBB
      PF00069 #RRGGBB
      DomainName|PF00069 #RRGGBB

    Lines beginning with # are ignored. Colors should be SVG-compatible,
    preferably hex colors such as #4E79A7 for best editor compatibility.
    """
    if path is None:
        return {}
    if not path.exists():
        die(f"Color map file does not exist: {path}")
    color_map: Dict[str, str] = {}
    with path.open() as handle:
        for n, raw in enumerate(handle, start=1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            if "," in line:
                parts = [x.strip() for x in line.split(",", 1)]
            else:
                parts = line.split(None, 1)
            if len(parts) != 2 or not parts[0] or not parts[1]:
                die(f"Invalid color map line {n}: {raw.rstrip()}")
            color_map[parts[0]] = parts[1]
    return color_map


def base_profile_key(hit: DomainHit) -> str:
    """Stable HMM profile identifier from HMMER domtblout."""
    return f"{hit.domain}|{hit.accession}" if hit.accession else hit.domain


def color_key(hit: DomainHit, color_by: str = "profile") -> str:
    """Return the exact key used for automatic color assignment.

    Choices:
      domain    = HMM NAME only, e.g. Pkinase
      accession = HMM accession only, e.g. PF00069.29; falls back to NAME
      profile   = NAME|ACCESSION; safest default for Pfam
      hit       = each retained rectangle gets its own color using coordinates

    The previous versions hid this decision inside domain_key(), which made it
    hard to diagnose cases where HMMER reported the same NAME/ACC for every
    profile. This function makes the key explicit and selectable.
    """
    if color_by == "domain":
        return hit.domain
    if color_by == "accession":
        return hit.accession or hit.domain
    if color_by == "hit":
        return f"{hit.protein}:{hit.start}-{hit.end}|{base_profile_key(hit)}"
    # default: profile
    return base_profile_key(hit)


def domain_label_from_key(key: str) -> str:
    # For hit-level color keys, strip the coordinate prefix in the legend.
    if ":" in key and "|" in key and key.split("|", 1)[0].count(":") >= 1:
        key = key.split("|", 1)[1]
    if "|" in key:
        name, accession = key.split("|", 1)
        return f"{name} ({accession})" if accession else name
    return key


def custom_color_for_hit(hit: DomainHit, color_map: Dict[str, str]) -> Optional[str]:
    """Return a user-provided color if any accepted key matches this hit."""
    keys = [base_profile_key(hit), hit.domain]
    if hit.accession:
        keys.append(hit.accession)
    for key in keys:
        if key in color_map:
            return color_map[key]
    return None


def build_domain_color_table(
    hits: List[DomainHit],
    color_map: Optional[Dict[str, str]] = None,
    color_by: str = "profile",
) -> Dict[str, str]:
    """Assign one visibly different color to each observed color key.

    Colors are assigned by first appearance in the filtered hit list, not by a
    hash. Therefore, if the SVG contains N distinct color keys, the first N
    keys receive the first N palette colors exactly once.
    """
    color_map = color_map or {}
    ordered_keys: List[str] = []
    representative: Dict[str, DomainHit] = {}

    for hit in sorted(hits, key=lambda h: (h.protein, h.start, h.end, h.domain, h.accession)):
        key = color_key(hit, color_by=color_by)
        if key not in representative:
            representative[key] = hit
            ordered_keys.append(key)

    assigned: Dict[str, str] = {}
    auto_index = 0
    for key in ordered_keys:
        hit = representative[key]
        custom = custom_color_for_hit(hit, color_map)
        if custom:
            assigned[key] = custom
        else:
            assigned[key] = generated_color(auto_index)
            auto_index += 1
    return assigned


def color_for_hit(
    hit: DomainHit,
    domain_colors: Dict[str, str],
    color_map: Optional[Dict[str, str]] = None,
    color_by: str = "profile",
) -> str:
    color_map = color_map or {}
    custom = custom_color_for_hit(hit, color_map)
    if custom:
        return custom
    return domain_colors.get(color_key(hit, color_by=color_by), generated_color(0))

def svg_text(x: float, y: float, text: str, size: int = 12, anchor: str = "start", weight: str = "normal") -> str:
    return (
        f'<text x="{x:.1f}" y="{y:.1f}" font-family="Arial, Helvetica, sans-serif" '
        f'font-size="{size}" font-weight="{weight}" text-anchor="{anchor}">{html.escape(text)}</text>'
    )


def write_svg(
    proteins: Dict[str, Protein],
    hits: List[DomainHit],
    out_svg: Path,
    width: int,
    row_height: int,
    left_margin: int,
    right_margin: int,
    show_labels: bool,
    title: str,
    color_map: Optional[Dict[str, str]] = None,
    color_by: str = "profile",
) -> None:
    by_protein: Dict[str, List[DomainHit]] = {p: [] for p in proteins}
    for h in hits:
        by_protein.setdefault(h.protein, []).append(h)

    protein_order = list(proteins.keys())
    max_len = max(p.length for p in proteins.values())
    map_width = width - left_margin - right_margin
    height = 75 + row_height * len(protein_order) + 50
    scale = map_width / max_len
    domain_colors = build_domain_color_table(hits, color_map, color_by=color_by)

    svg: List[str] = []
    svg.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">')
    svg.append('<rect width="100%" height="100%" fill="white"/>')
    svg.append(svg_text(20, 30, title, size=18, weight="bold"))
    svg.append(svg_text(left_margin, 55, f"Scale: longest protein = {max_len:,} aa", size=11))

    y0 = 90
    for i, prot_id in enumerate(protein_order):
        p = proteins[prot_id]
        y = y0 + i * row_height
        line_y = y + 20
        prot_w = p.length * scale

        label = f"{p.name} ({p.length:,} aa)"
        svg.append(svg_text(20, line_y + 4, label, size=12))
        svg.append(f'<line x1="{left_margin}" y1="{line_y}" x2="{left_margin + prot_w:.1f}" y2="{line_y}" stroke="#333" stroke-width="3" stroke-linecap="round"/>')

        for h in sorted(by_protein.get(prot_id, []), key=lambda x: (x.start, x.end)):
            x = left_margin + (h.start - 1) * scale
            w = max(1.5, h.span * scale)
            rect_y = line_y - 12
            color = color_for_hit(h, domain_colors, color_map, color_by=color_by)
            key = color_key(h, color_by=color_by)
            label_text = domain_label_from_key(key)
            tooltip = (
                f"{h.protein}: {label_text} {h.start}-{h.end} aa; "
                f"sequence score={h.sequence_score:.1f}; sequence E={h.sequence_evalue:.2g}; "
                f"domain i-E={h.evalue:.2g}; domain score={h.score:.1f}; acc={h.accuracy:.2f}"
            )
            svg.append(f'<g class="domain" data-domain="{html.escape(h.domain)}" data-accession="{html.escape(h.accession)}" data-color-key="{html.escape(key)}">')
            svg.append(f'<title>{html.escape(tooltip)}</title>')
            svg.append(f'<rect x="{x:.1f}" y="{rect_y:.1f}" width="{w:.1f}" height="24" rx="5" ry="5" fill="{color}" stroke="#222" stroke-width="1"/>')
            if show_labels and w > 35:
                short = h.domain
                if len(short) > 18 and w < 100:
                    short = short[:15] + "..."
                svg.append(svg_text(x + w / 2, rect_y + 16, short, size=10, anchor="middle"))
            svg.append('</g>')

    # Legend: only include domains that occur at least once.
    legend_keys = list(domain_colors.keys())
    if legend_keys:
        legend_y = y0 + len(protein_order) * row_height + 25
        svg.append(svg_text(20, legend_y, "Domains", size=13, weight="bold"))
        x = 95
        y = legend_y - 12
        for key in legend_keys[:30]:
            label = domain_label_from_key(key)
            svg.append(f'<rect x="{x}" y="{y}" width="16" height="12" fill="{domain_colors[key]}" stroke="#222" stroke-width="0.6"/>')
            svg.append(svg_text(x + 22, y + 11, label, size=10))
            x += 22 + max(60, len(label) * 6)
            if x > width - 160:
                x = 95
                y += 18
        if len(legend_keys) > 30:
            svg.append(svg_text(x, y + 11, f"+ {len(legend_keys) - 30} more", size=10))

    svg.append('</svg>')
    out_svg.write_text("\n".join(svg) + "\n")


def write_tsv(hits: List[DomainHit], out_tsv: Path) -> None:
    with out_tsv.open("w") as out:
        out.write(
            "protein\tprotein_len\tdomain\taccession\tstart\tend\thmm_start\thmm_end\t"
            "sequence_evalue\tsequence_score\tdomain_i_evalue\tdomain_score\taccuracy\tdescription\n"
        )
        for h in sorted(hits, key=lambda x: (x.protein, x.start, x.end, x.domain)):
            out.write("\t".join(map(str, [
                h.protein, h.protein_len, h.domain, h.accession, h.start, h.end,
                h.hmm_start, h.hmm_end, f"{h.sequence_evalue:.3g}",
                f"{h.sequence_score:.2f}", f"{h.evalue:.3g}", f"{h.score:.2f}",
                f"{h.accuracy:.2f}", h.description,
            ])) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Scan proteins against Pfam/HMMER profiles and draw editable SVG domain maps."
    )
    parser.add_argument("--proteins", required=True, type=Path, help="Input protein FASTA file")
    parser.add_argument("--hmms", required=True, help="Text file of .hmm paths, or comma-separated .hmm paths")
    parser.add_argument("--out", required=True, type=Path, help="Output SVG file")
    parser.add_argument("--tsv", type=Path, help="Optional output TSV of retained domain hits")
    parser.add_argument("--workdir", type=Path, help="Directory for concatenated HMM DB and HMMER outputs")
    parser.add_argument("--cpu", type=int, default=1, help="Threads for hmmsearch [default: 1]")
    parser.add_argument("--threshold", type=float, default=21.0, help="hmmsearch sequence bit-score reporting threshold (-T) [default: 21]")
    parser.add_argument("--min-hmm-coverage", type=float, default=0.0, help="Minimum fraction of HMM model covered [default: 0.0]")
    parser.add_argument("--max-overlap-fraction", type=float, default=0.50, help="Discard lower-scoring domain if overlap exceeds this fraction of shorter hit [default: 0.50]")
    parser.add_argument("--width", type=int, default=1200, help="SVG width in pixels/user units [default: 1200]")
    parser.add_argument("--row-height", type=int, default=70, help="Vertical spacing per protein [default: 70]")
    parser.add_argument("--no-labels", action="store_true", help="Do not draw domain names inside rectangles")
    parser.add_argument("--title", default="Protein domain architecture", help="SVG title")
    parser.add_argument("--colors", type=Path, help="Optional domain/accession color map file: '<domain_or_accession> <#RRGGBB>' or CSV")
    parser.add_argument("--color-by", choices=["profile", "domain", "accession", "hit"], default="profile", help="What gets a distinct automatic color: profile=NAME|ACCESSION, domain=NAME, accession=ACC, hit=each retained rectangle [default: profile]")
    parser.add_argument("--debug-colors", action="store_true", help="Print the exact color keys and assigned colors to stderr")
    parser.add_argument("--quiet", action="store_true", help="Suppress progress messages")
    args = parser.parse_args()

    if not args.proteins.exists():
        die(f"Protein FASTA does not exist: {args.proteins}")
    if args.cpu < 1:
        die("--cpu must be >= 1")
    if not (0 <= args.max_overlap_fraction <= 1):
        die("--max-overlap-fraction must be between 0 and 1")
    if not (0 <= args.min_hmm_coverage <= 1):
        die("--min-hmm-coverage must be between 0 and 1")

    check_exe("hmmsearch")

    proteins = read_fasta_lengths(args.proteins)
    hmm_paths = parse_hmm_arg(args.hmms)
    hmm_descriptions = read_hmm_descriptions(hmm_paths)
    color_map = read_color_map(args.colors)

    temp_ctx = None
    if args.workdir:
        workdir = args.workdir
        workdir.mkdir(parents=True, exist_ok=True)
    else:
        temp_ctx = tempfile.TemporaryDirectory(prefix="pfam_domain_svg_")
        workdir = Path(temp_ctx.name)

    hmm_queries = workdir / "profiles.concat.hmm"
    tblout = workdir / "hmmsearch.tblout"
    domtblout = workdir / "hmmsearch.domtblout"

    # Rebuild on every run so a reused work directory cannot silently retain a
    # stale profile collection. hmmsearch does not require hmmpress.
    concatenate_hmms(hmm_paths, hmm_queries)

    run_hmmsearch(
        proteins=args.proteins,
        hmm_queries=hmm_queries,
        tblout=tblout,
        domtblout=domtblout,
        cpu=args.cpu,
        threshold=args.threshold,
        quiet=args.quiet,
    )

    # Use the sequence-level table to admit protein/profile pairs, then read
    # the domain-level table for the coordinates that will be plotted.
    accepted = parse_tblout(tblout)
    raw_hits = parse_domtblout(
        domtblout,
        proteins,
        accepted,
        hmm_descriptions,
        args.min_hmm_coverage,
    )
    # Resolve overlapping annotations before SVG layout and the optional TSV export.
    hits = resolve_overlaps(raw_hits, args.max_overlap_fraction)

    plotted_pairs = {(h.protein, h.domain, h.accession) for h in raw_hits}
    missing_coordinates = sorted(set(accepted) - plotted_pairs)
    if missing_coordinates:
        print(
            f"WARNING: {len(missing_coordinates)} --tblout protein/profile pair(s) had no "
            "domain coordinates passing the coordinate/coverage filters and cannot be drawn.",
            file=sys.stderr,
        )

    if args.debug_colors or not args.quiet:
        color_table = build_domain_color_table(hits, color_map, color_by=args.color_by)
        if not args.quiet:
            print(f"Color mode: {args.color_by}", file=sys.stderr)
            print(f"Distinct automatic color keys: {len(color_table)}", file=sys.stderr)
            if len(color_table) == 1 and len(hits) > 1:
                print("WARNING: All retained hits have the same color key. If these should be visually distinct, your HMM profiles may share the same NAME/ACC fields, or you should run with --color-by hit.", file=sys.stderr)
        if args.debug_colors:
            print("Color assignments:", file=sys.stderr)
            for k, v in color_table.items():
                print(f"  {v}	{k}", file=sys.stderr)

    write_svg(
        proteins=proteins,
        hits=hits,
        out_svg=args.out,
        width=args.width,
        row_height=args.row_height,
        left_margin=230,
        right_margin=40,
        show_labels=not args.no_labels,
        title=args.title,
        color_map=color_map,
        color_by=args.color_by,
    )
    if args.tsv:
        write_tsv(hits, args.tsv)

    if not args.quiet:
        print(f"Proteins: {len(proteins)}", file=sys.stderr)
        print(f"Protein/profile pairs passing --T {args.threshold:g}: {len(accepted)}", file=sys.stderr)
        print(f"Raw coordinate hits for accepted pairs: {len(raw_hits)}", file=sys.stderr)
        print(f"Retained domain hits after overlap resolution: {len(hits)}", file=sys.stderr)
        print(f"Wrote SVG: {args.out}", file=sys.stderr)
        if args.tsv:
            print(f"Wrote TSV: {args.tsv}", file=sys.stderr)

    if temp_ctx is not None:
        temp_ctx.cleanup()


if __name__ == "__main__":
    main()
