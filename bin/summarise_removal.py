#!/usr/bin/env python3
"""
Build one row of the per-sample removal summary.

Inputs
  --stage-stats       STAGE=FILE pairs in pipeline order, from seqkit stats --tabular
                      (one row per FASTQ). Stages: raw, qc, deacon, diamond, kraken2, minimap2;
                      qc is absent with --skip_qc, removal steps only if selected.
  --tools             the --tools value the pipeline ran with (recorded in the table)
  --kraken2-report    optional Kraken2 report, on the reads ENTERING the kraken2 step, so
                      its reference counts are what the earlier steps left behind
  --reference-taxids  optional space/comma separated taxids to highlight

Columns are the same whichever steps ran; a step that did not run reports NA.

Read counts are summed across files, so a paired-end sample counts both mates.
Kraken2 counts fragments (a pair is one fragment), as reported by Kraken2.
"""

import argparse
import csv
import re
import sys


STAGES = ["raw", "qc", "deacon", "diamond", "kraken2", "minimap2"]
REMOVAL_STEPS = ["deacon", "diamond", "kraken2", "minimap2"]


def seqkit_reads(path):
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return sum(int(r["num_seqs"].replace(",", "")) for r in rows)


def kraken_reference_hits(path, taxids):
    """Sum clade-level read counts for the requested taxids (children included)."""
    hits, total = 0, 0
    found = []
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) not in (6, 8):  # 8 with --report-minimizer-data
                continue
            try:
                clade_reads = int(parts[1])
            except ValueError:
                continue  # header line
            # taxid and name are always the last two columns
            taxid, name = parts[-2].strip(), parts[-1].strip()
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
    p.add_argument("--tools", required=True)
    p.add_argument("--stage-stats", required=True, nargs="+", metavar="STAGE=FILE")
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

    counts = {}
    order = []
    for item in a.stage_stats:
        stage, _, path = item.partition("=")
        if stage not in STAGES or not path:
            p.error(
                f"--stage-stats: bad item '{item}', expected STAGE=FILE with STAGE in {STAGES}"
            )
        counts[stage] = seqkit_reads(path)
        order.append(stage)

    raw = counts["raw"]
    clean = counts[order[-1]]

    row = {
        "sample": a.sample,
        "platform": a.platform,
        "layout": a.layout,
        "tools": a.tools,
        "reads_raw": raw,
        "reads_after_qc": counts.get("qc"),
        "removed_qc": raw - counts["qc"] if "qc" in counts else None,
    }
    # Each removal step: reads in (output of the previous stage that ran) minus reads out
    removed = {
        stage: counts[prev] - counts[stage]
        for prev, stage in zip(order, order[1:])
        if stage in REMOVAL_STEPS
    }
    for stage in REMOVAL_STEPS:  # fixed column order, NA for steps that did not run
        row[f"removed_{stage}"] = removed.get(stage)
    row["reads_clean"] = clean
    row["pct_retained"] = round(100 * clean / raw, 3) if raw else 0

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
