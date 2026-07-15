#!/usr/bin/env python3
"""
RepeatSum
=========
Author: Muhammad Salman

Summarize RepeatMasker `.out` annotations into genome-wide and
per-chromosome bp/percentage tables, at both the repeat class level
(e.g. LINE, DNA, LTR) and the class/family level (e.g. LINE/L1).
"""

import argparse
import os
import re
import sys
from collections import defaultdict
from datetime import datetime

import numpy as np
import pandas as pd

TOOL_NAME = "RepeatSum"
AUTHOR = "Muhammad Salman"
__version__ = "1.0.0"

REPO_URL = f"https://github.com/salmanento/{TOOL_NAME}"
RELEASE_YEAR = "2026"

_BANNER_WIDTH = 60


def build_banner():
    inner = _BANNER_WIDTH - 2

    def line(text=""):
        return "#" + text.center(inner) + "#"

    return "\n".join([
        "#" * _BANNER_WIDTH,
        line(f"{TOOL_NAME} v{__version__}"),
        "#" + "-" * inner + "#",
        line("A simple tool to summarize"),
        line("RepeatMasker output"),
        line(f"Author: {AUTHOR}"),
        "#" * _BANNER_WIDTH,
    ])


def build_citation():
    """Citation for this repository, with today's date as the access
    date (the actual date accessed, since that's specific to whoever
    is citing it)."""
    access_date = datetime.now().strftime("%d %B %Y").lstrip("0")
    return f'Salman M. "{TOOL_NAME}." GitHub, {RELEASE_YEAR}, {REPO_URL}. Accessed {access_date}.'


_NATSORT_RE = re.compile(r"(\d+)")


def natural_sort_key(name):
    return [int(part) if part.isdigit() else part.lower()
            for part in _NATSORT_RE.split(name)]


# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------

def eprint(*args, **kwargs):
    print(*args, file=sys.stderr, **kwargs)


def get_chrom_lengths(fasta_path):
    """Return {sequence_name: length_bp} for every sequence in the FASTA.
    Uses pyfaidx if available (fast, index-based), otherwise falls back to
    Biopython (slower, works everywhere)."""
    try:
        from pyfaidx import Fasta
        fa = Fasta(fasta_path, build_index=True)
        return {name: len(fa[name]) for name in fa.keys()}
    except ImportError:
        from Bio import SeqIO
        return {record.id: len(record.seq) for record in SeqIO.parse(fasta_path, "fasta")}


def parse_rm_out(rm_out_path):
    """Parse a RepeatMasker .out file into per-chromosome hit lists.

    Expects the standard RepeatMasker .out format: 3 header lines, then
    whitespace-delimited columns where (1-indexed) column 1 is the
    alignment score, column 5 is the chromosome, columns 6/7 are the
    start/end coordinates, column 11 is the Class/Family string
    (e.g. 'LINE/L1'), and the last column is RepeatMasker's internal
    element ID (fragments of one interrupted repeat share the same ID).
    Files in a different format (e.g. GFF/cross_match) will not parse
    correctly.

    Returns:
      hits_by_chrom: {chrom: [(start, end, score, family_code, elem_id), ...]}
      family_labels: [class_family_string, ...] indexed by family_code
      family_to_class: {family_code: class_label_string}
    """
    hits_by_chrom = defaultdict(list)
    family_code_of = {}       # class_family string -> code
    family_labels = []        # code -> class_family string
    family_to_class = {}      # code -> class label string

    with open(rm_out_path) as f:
        lines = f.readlines()[3:]

    for line in lines:
        cols = line.strip().split()
        if len(cols) < 15:
            continue
        try:
            score = int(cols[0])
        except ValueError:
            continue
        chrom = cols[4]
        start = int(cols[5]) - 1
        end = int(cols[6])
        if start >= end:
            continue
        class_family = cols[10]
        elem_id = cols[-2] if cols[-1] == "*" else cols[-1]

        code = family_code_of.get(class_family)
        if code is None:
            code = len(family_labels) + 1  # reserve 0 as "unclaimed"
            family_code_of[class_family] = code
            family_labels.append(class_family)
            class_label = class_family.split("/")[0] if "/" in class_family else class_family
            family_to_class[code] = class_label

        hits_by_chrom[chrom].append((start, end, score, code, elem_id))

    if not hits_by_chrom:
        eprint("ERROR: no repeat records parsed from the .out file. "
               "Check that it is a standard RepeatMasker .out file.")
        sys.exit(1)

    return hits_by_chrom, family_labels, family_to_class


def count_elements(hits_by_chrom):
    """Count repeat elements per family code, merging fragments of one
    interrupted repeat (same chromosome + RepeatMasker ID) into a single
    element, so a repeat broken into multiple alignment rows is counted
    once rather than once per fragment."""
    family_elements = defaultdict(int)
    for chrom, hits in hits_by_chrom.items():
        seen_ids = {}
        for _, _, score, code, elem_id in hits:
            key = (chrom, elem_id)
            if key not in seen_ids:
                seen_ids[key] = code
                family_elements[code] += 1
    return family_elements


def resolve_chromosome(hits, chrom_len):
    """Resolve overlapping hits on one chromosome base-by-base: at each
    position, the hit with the highest Smith-Waterman (SW) alignment
    score covering it wins. Returns {family_code: non_overlapping_bp}
    for this chromosome."""
    if not hits or chrom_len <= 0:
        return {}

    score_arr = np.zeros(chrom_len, dtype=np.int32)
    code_arr = np.zeros(chrom_len, dtype=np.int32)

    for start, end, score, code, _elem_id in sorted(hits, key=lambda h: h[2], reverse=True):
        end = min(end, chrom_len)
        if start >= end:
            continue
        score_view = score_arr[start:end]
        beats_current = score_view < score
        if beats_current.any():
            score_view[beats_current] = score
            code_arr[start:end][beats_current] = code

    owned = code_arr[code_arr != 0]
    if owned.size == 0:
        return {}
    codes, counts = np.unique(owned, return_counts=True)
    return dict(zip(codes.tolist(), counts.tolist()))


def build_genome_csv(label_bp, label_counts, genome_size, label_col_name, out_csv):
    """Write genome-wide Counts / Masked_bp / Genome_percent CSV, sorted
    by bp descending. 'Counts' is the copy number of that repeat type --
    the number of distinct insertions found genome-wide, with fragments
    of one interrupted repeat (same RepeatMasker ID) merged into a
    single copy. Returns total masked bp."""
    rows = sorted(label_bp.items(), key=lambda x: x[1], reverse=True)
    df = pd.DataFrame(
        [[label, label_counts.get(label, 0), int(bp), round((bp / genome_size) * 100, 2)]
         for label, bp in rows],
        columns=[label_col_name, "Counts", "Masked_bp", "Genome_percent"],
    )
    df.to_csv(out_csv, index=False)
    return sum(bp for _, bp in rows)


def build_chromosome_csv(chrom_label_bp, chrom_lengths, out_csv):
    """Write per-chromosome bp-by-label CSV with Total_bp, Total_percent
    (repeat content as % of that chromosome's own length), and
    Repeat_share_pct (this chromosome's share of the genome-wide total
    repeat content -- sums to 100% across all rows)."""
    labels = sorted({lbl for d in chrom_label_bp.values() for lbl in d})
    chrom_total_bp = {chrom: sum(d.values()) for chrom, d in chrom_label_bp.items()}
    grand_total_bp = sum(chrom_total_bp.values())

    records = []
    for chrom in sorted(chrom_label_bp.keys(), key=natural_sort_key):
        row = {"Chromosome": chrom}
        for lbl in labels:
            row[lbl] = chrom_label_bp[chrom].get(lbl, 0)
        total_bp = chrom_total_bp[chrom]
        row["Total_bp"] = total_bp
        clen = chrom_lengths.get(chrom)
        row["Total_percent"] = round((total_bp / clen) * 100, 2) if clen else None
        row["Repeat_share_pct"] = round((total_bp / grand_total_bp) * 100, 2) if grand_total_bp else None
        records.append(row)
    df = pd.DataFrame(records).set_index("Chromosome")
    df.to_csv(out_csv)


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------

def build_parser():
    parser = argparse.ArgumentParser(
        prog=TOOL_NAME,
        description="Summarize RepeatMasker .out annotations at the class "
                    "and class/family level, genome-wide and per chromosome.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "-f", "--fasta", required=True, metavar="FASTA",
        help="Genome FASTA file used to compute genome size",
    )
    parser.add_argument(
        "-r", "--rmout", required=True, metavar="RM_OUT",
        help="RepeatMasker .out annotation file",
    )
    parser.add_argument(
        "-o", "--output", default=".", metavar="DIR",
        help="Output directory for summary CSVs (created if missing)",
    )
    parser.add_argument(
        "-v", "--version", action="version",
        version=f"{TOOL_NAME} v{__version__}",
    )
    return parser


def main():
    parser = build_parser()
    args = parser.parse_args()

    print(build_banner())
    print()

    if not os.path.isfile(args.fasta):
        eprint(f"ERROR: FASTA file not found: {args.fasta}")
        sys.exit(1)
    if not os.path.isfile(args.rmout):
        eprint(f"ERROR: RepeatMasker .out file not found: {args.rmout}")
        sys.exit(1)

    os.makedirs(args.output, exist_ok=True)

    def outpath(name):
        return os.path.join(args.output, name)

    print(f"[1/3] Computing genome size from {args.fasta} ...")
    chrom_lengths = get_chrom_lengths(args.fasta)
    genome_size = sum(chrom_lengths.values())
    print(f"      Genome size: {genome_size:,} bp ({len(chrom_lengths):,} sequences)")

    print(f"[2/3] Parsing {args.rmout} ...")
    hits_by_chrom, family_labels, family_to_class = parse_rm_out(args.rmout)
    n_hits = sum(len(h) for h in hits_by_chrom.values())
    print(f"      {n_hits:,} hits parsed across {len(hits_by_chrom):,} sequences")

    print("[3/3] Resolving overlaps and writing summary tables ...")
    family_genome_bp = defaultdict(int)
    class_genome_bp = defaultdict(int)
    family_chrom_bp = {}
    class_chrom_bp = {}
    unmatched_chroms = []

    for chrom, hits in hits_by_chrom.items():
        chrom_len = chrom_lengths.get(chrom)
        if not chrom_len:
            chrom_len = max(end for _, end, _, _, _ in hits)
            unmatched_chroms.append(chrom)

        code_bp = resolve_chromosome(hits, chrom_len)

        fam_bp, cls_bp = {}, {}
        for code, bp in code_bp.items():
            label = family_labels[code - 1]
            cls = family_to_class[code]
            fam_bp[label] = fam_bp.get(label, 0) + bp
            cls_bp[cls] = cls_bp.get(cls, 0) + bp
            family_genome_bp[label] += bp
            class_genome_bp[cls] += bp

        family_chrom_bp[chrom] = fam_bp
        class_chrom_bp[chrom] = cls_bp

    if unmatched_chroms:
        eprint(f"WARNING: {len(unmatched_chroms):,} sequence name(s) in the .out file "
               f"were not found in the FASTA (e.g. '{unmatched_chroms[0]}'); their length "
               f"was estimated from the rightmost hit instead, so Total_percent for those "
               f"rows may be inaccurate.")

    family_code_counts = count_elements(hits_by_chrom)
    family_counts = {family_labels[code - 1]: n for code, n in family_code_counts.items()}
    class_counts = defaultdict(int)
    for code, n in family_code_counts.items():
        class_counts[family_to_class[code]] += n

    class_csv = outpath("repeat_class_summary.csv")
    super_csv = outpath("repeat_classfamily_summary.csv")
    chrom_class_csv = outpath("chromosome_class_summary.csv")
    chrom_super_csv = outpath("chromosome_classfamily_summary.csv")

    masked_total = build_genome_csv(class_genome_bp, class_counts, genome_size, "Class", class_csv)
    build_genome_csv(family_genome_bp, family_counts, genome_size, "Class_Family", super_csv)
    build_chromosome_csv(class_chrom_bp, chrom_lengths, chrom_class_csv)
    build_chromosome_csv(family_chrom_bp, chrom_lengths, chrom_super_csv)

    summary_lines = [
        "Summary",
        "-------",
        f"Genome size:                 {genome_size:,} bp",
        f"Total masked (non-overlap.): {masked_total:,} bp",
        f"Genome masked:               {round((masked_total / genome_size) * 100, 2)} %",
        "",
        "For details, view output files.",
        "",
        f"Output files written to: {os.path.abspath(args.output)}",
        "  - summary.txt",
        "  - repeat_class_summary.csv",
        "  - repeat_classfamily_summary.csv",
        "  - chromosome_class_summary.csv",
        "  - chromosome_classfamily_summary.csv",
    ]
    with open(outpath("summary.txt"), "w") as f:
        f.write("\n".join(summary_lines) + "\n")

    print("\n" + "\n".join(summary_lines))

    print(f"\n{TOOL_NAME} finished. Repeat landscape summarized successfully.")
    print("\nIf you find this tool useful, please consider citing:")
    print(f"  {build_citation()}")


if __name__ == "__main__":
    main()
