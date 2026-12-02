#!/usr/bin/env python3
"""
MultiQC custom-content line graphs from validation_by_accuracy.tsv (all samples):

  validation_sensitivity_observed_mqc.json   sensitivity vs observed read accuracy
  validation_fpr_observed_mqc.json           false-positive rate vs observed read accuracy
  validation_sensitivity_true_mqc.json       sensitivity vs true (simulated) read identity

x = the middle of each Phred bin (the open top bin is plotted 2.5 Q above its edge),
one line per spiked sample and step ('overall' = all steps together). Bins with fewer
than --min-reads reads in the denominator are left out, so single reads do not draw lines.
"""

import argparse
import csv
import json
import re
import sys


def x_of(label):
    m = re.match(r"^Q([0-9.]+)-([0-9.]+)$", label)
    if m:
        lo, hi = map(float, m.groups())
        return round((lo + hi) / 2, 2)
    m = re.match(r"^Q([0-9.]+)\+$", label)
    if m:
        return float(m.group(1)) + 2.5
    return None


PLOTS = [
    # file id, measure, value column, denominator column, title, y label, description
    ("validation_sensitivity_observed", "observed_q", "sensitivity", "synthetic_in",
     "Validation: sensitivity by observed read accuracy", "Sensitivity (share of reference reads removed)",
     "Share of synthetic reference reads each step removed, by the read's mean base quality."),
    ("validation_fpr_observed", "observed_q", "false_positive_rate", "background_in",
     "Validation: false-positive rate by observed read accuracy", "False-positive rate (share of sample reads removed)",
     "Share of the sample's own reads each step removed, by the read's mean base quality."),
    ("validation_sensitivity_true", "true_q", "sensitivity", "synthetic_in",
     "Validation: sensitivity by true read identity", "Sensitivity (share of reference reads removed)",
     "Share of synthetic reference reads each step removed, by the identity the simulator gave the read."),
]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("tsv", help="validation_by_accuracy.tsv")
    p.add_argument("--min-reads", type=int, default=10)
    a = p.parse_args(argv)

    with open(a.tsv) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    for fid, measure, col, den, title, ylab, desc in PLOTS:
        data = {}
        for r in rows:
            if r.get("measure") != measure or r.get(col) in (None, "", "NA"):
                continue
            x = x_of(r["bin"])
            n = r.get(den)
            if x is None or n in (None, "", "NA") or int(n) < a.min_reads:
                continue
            data.setdefault(f"{r['sample']} · {r['step']}", {})[x] = float(r[col])
        if not data:
            continue
        out = {
            "id": fid,
            "section_name": title,
            "description": desc + f" Bins with fewer than {a.min_reads} reads are not shown.",
            "plot_type": "linegraph",
            "pconfig": {
                "id": fid + "_plot",
                "title": title,
                "xlab": "Read accuracy (Phred Q: 10 = 90%, 20 = 99%, 30 = 99.9%)",
                "ylab": ylab,
                "ymin": 0,
                "ymax": 1,
                "tt_label": "Q{point.x}: {point.y:.3f}",
            },
            "data": {k: dict(sorted(v.items())) for k, v in sorted(data.items())},
        }
        with open(f"{fid}_mqc.json", "w") as fh:
            json.dump(out, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
