#!/usr/bin/env python3
"""
Build one row of the per-sample removal summary.

Inputs
  --raw-stats / --clean-stats  seqkit stats --tabular output (one row per FASTQ)
  --deacon-json                Deacon --summary JSON for stage 1
  --kraken2-report             optional Kraken2 report (on final cleaned reads)
  --reference-taxids           optional space/comma separated taxids to highlight

Read counts are summed across files, so a paired-end sample counts both mates.
Kraken2 counts fragments (a pair is one fragment), as reported by Kraken2.
"""

import argparse
import csv
import json
import re
import sys


def seqkit_reads(path):
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return sum(int(r["num_seqs"].replace(",", "")) for r in rows)


def deacon_counts(path):
    with open(path) as fh:
        d = json.load(fh)
    # Deacon summary keys (v0.15+): seqs_in, seqs_out, seqs_removed, bp_in, bp_out, bp_removed
    seqs_in = d.get("seqs_in")
    seqs_out = d.get("seqs_out")
    removed = d.get(
        "seqs_removed",
        (seqs_in - seqs_out) if seqs_in is not None and seqs_out is not None else None,
    )
    return seqs_in, seqs_out, removed


def kraken_reference_hits(path, taxids):
    """Sum clade-level read counts for the requested taxids (children included)."""
    hits, total = 0, 0
    found = []
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                continue
            clade_reads, taxid, name = int(parts[1]), parts[4].strip(), parts[5].strip()
            if taxid in ("0", "1"):  # unclassified + root -> total fragments
                total += clade_reads
            if taxid in taxids and clade_reads > 0:
                hits += clade_reads
                found.append(f"{name}({taxid}):{clade_reads}")
    return hits, total, ";".join(found)


def main(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--sample", required=True)
    p.add_argument("--platform", required=True)
    p.add_argument("--layout", required=True, choices=["single", "paired"])
    p.add_argument("--raw-stats", required=True)
    p.add_argument("--clean-stats", required=True)
    p.add_argument("--deacon-json", required=True)
    p.add_argument("--kraken2-report")
    p.add_argument("--reference-taxids", default="")
    p.add_argument(
        "--residual-threshold",
        type=float,
        default=0.0,
        help="Flag sample if reference-assigned fragments / classified fragments exceeds this fraction",
    )
    p.add_argument("-o", "--output", required=True)
    a = p.parse_args(argv)

    raw = seqkit_reads(a.raw_stats)
    clean = seqkit_reads(a.clean_stats)
    d_in, d_out, d_removed = deacon_counts(a.deacon_json)

    qc_removed = raw - d_in if d_in is not None else None
    align_removed = d_out - clean if d_out is not None else None

    row = {
        "sample": a.sample,
        "platform": a.platform,
        "layout": a.layout,
        "reads_raw": raw,
        "reads_after_qc": d_in,
        "removed_qc": qc_removed,
        "removed_deacon": d_removed,
        "removed_alignment": align_removed,
        "reads_clean": clean,
        "pct_retained": round(100 * clean / raw, 3) if raw else 0,
    }

    if a.kraken2_report:
        taxids = set(t for t in re.split(r"[,\s]+", a.reference_taxids) if t)
        hits, total, detail = kraken_reference_hits(a.kraken2_report, taxids)
        frac = hits / total if total else 0
        row.update(
            {
                "kraken2_fragments": total,
                "kraken2_reference_fragments": hits,
                "kraken2_reference_fraction": round(frac, 6),
                "kraken2_reference_taxa": detail,
                "residual_reference_flag": "FLAG"
                if taxids and frac > a.residual_threshold
                else "ok",
            }
        )

    with open(a.output, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(row), delimiter="\t")
        w.writeheader()
        w.writerow({k: ("NA" if v is None else v) for k, v in row.items()})


if __name__ == "__main__":
    sys.exit(main())
