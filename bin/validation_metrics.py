#!/usr/bin/env python3
"""
Validation metrics for one spiked sample.

Truth: synthetic reads (names starting SYNREF_) come from the reference and should be
removed (positives); background reads come from the user's sample and should be kept
(negatives).

Inputs
  --stage-counts           STAGE=FILE pairs in pipeline order. Each FILE is a two-line TSV
                           (stage, synthetic, background) from VALIDATION_COUNT.
                           Stages: raw, qc, deacon, minimap2, diamond, kraken2.
  --final-synthetic-names  synthetic read headers still present after the last step
                           (the false negatives), written out with --missed.

Output: one row per removal step, then one 'overall' row for all steps together, and a
'qc' row showing what fastp dropped (QC is not reference removal, so its losses are
reported but kept out of the confusion matrix). Counts are reads: a pair counts twice.

For a removal step, among the reads entering it:
  TP = synthetic removed      FN = synthetic kept
  FP = background removed     TN = background kept
"""

import argparse
import csv
import sys

STAGES = ["raw", "qc", "deacon", "minimap2", "diamond", "kraken2"]
REMOVAL_STEPS = ["deacon", "minimap2", "diamond", "kraken2"]

COLUMNS = [
    "sample", "platform", "layout", "tools", "step",
    "synthetic_in", "background_in", "synthetic_out", "background_out",
    "TP", "FN", "FP", "TN",
    "sensitivity", "specificity", "precision", "f1", "accuracy",
    "false_negative_rate", "false_positive_rate", "share_of_synthetic_removed",
]


def read_counts(path):
    with open(path) as fh:
        row = next(csv.DictReader(fh, delimiter="\t"))
    return int(row["synthetic"]), int(row["background"])


def ratio(num, den):
    return round(num / den, 6) if den else None


def metrics(syn_in, bg_in, syn_out, bg_out):
    tp, fn = syn_in - syn_out, syn_out
    fp, tn = bg_in - bg_out, bg_out
    precision = ratio(tp, tp + fp)
    sensitivity = ratio(tp, tp + fn)
    f1 = (
        round(2 * precision * sensitivity / (precision + sensitivity), 6)
        if precision and sensitivity
        else (0.0 if precision is not None and sensitivity is not None else None)
    )
    return {
        "synthetic_in": syn_in,
        "background_in": bg_in,
        "synthetic_out": syn_out,
        "background_out": bg_out,
        "TP": tp,
        "FN": fn,
        "FP": fp,
        "TN": tn,
        "sensitivity": sensitivity,
        "specificity": ratio(tn, tn + fp),
        "precision": precision,
        "f1": f1,
        "accuracy": ratio(tp + tn, tp + tn + fp + fn),
        "false_negative_rate": ratio(fn, tp + fn),
        "false_positive_rate": ratio(fp, fp + tn),
    }


def main(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--sample", required=True)
    p.add_argument("--platform", required=True)
    p.add_argument("--layout", required=True, choices=["single", "paired"])
    p.add_argument("--tools", required=True)
    p.add_argument("--stage-counts", required=True, nargs="+", metavar="STAGE=FILE")
    p.add_argument("--final-synthetic-names", required=True)
    p.add_argument("-o", "--output", required=True)
    p.add_argument("--missed", required=True)
    a = p.parse_args(argv)

    counts, order = {}, []
    for item in a.stage_counts:
        stage, _, path = item.partition("=")
        if stage not in STAGES or not path:
            p.error(f"--stage-counts: bad item '{item}'")
        counts[stage] = read_counts(path)
        order.append(stage)

    base = {
        "sample": a.sample,
        "platform": a.platform,
        "layout": a.layout,
        "tools": a.tools,
    }
    rows = []

    # QC losses, reported separately
    if "qc" in counts:
        (s0, b0), (s1, b1) = counts["raw"], counts["qc"]
        rows.append({**base, "step": "qc", "synthetic_in": s0, "background_in": b0,
                     "synthetic_out": s1, "background_out": b1})

    # Removal steps, each measured on the reads entering it
    start = "qc" if "qc" in counts else "raw"
    steps = [s for s in order if s in REMOVAL_STEPS]
    total_tp = counts[start][0] - counts[order[-1]][0]
    prev = start
    for step in steps:
        row = {**base, "step": step, **metrics(*counts[prev], *counts[step])}
        row["share_of_synthetic_removed"] = ratio(row["TP"], total_tp)
        rows.append(row)
        prev = step

    # All removal steps together: from the reads entering removal to the final reads
    if steps:
        row = {**base, "step": "overall", **metrics(*counts[start], *counts[order[-1]])}
        row["share_of_synthetic_removed"] = 1.0 if total_tp else None
        rows.append(row)

    with open(a.output, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("NA" if r.get(k) is None else r[k]) for k in COLUMNS})

    # Synthetic reads that survived every step, with their simulated origin in the header
    with open(a.final_synthetic_names) as src, open(a.missed, "w") as dst:
        for line in src:
            dst.write(line[len("SYNREF_"):] if line.startswith("SYNREF_") else line)


if __name__ == "__main__":
    sys.exit(main())
