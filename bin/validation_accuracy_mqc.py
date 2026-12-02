#!/usr/bin/env python3
"""
MultiQC custom-content line graphs from validation_by_accuracy.tsv (all samples):

  validation_sensitivity_observed_mqc.json   sensitivity vs observed read accuracy
  validation_fpr_observed_mqc.json           false-positive rate vs observed read accuracy
  validation_sensitivity_true_mqc.json       sensitivity vs true (simulated) read identity

x = the middle of each Phred bin (the open top bin is plotted 2.5 Q above its edge),
one line per spiked sample and step ('overall' = all steps together). Bins with fewer
than --min-reads reads in the denominator are left out, so single reads do not draw lines.

With --comparison and --distributions (validation_fp_fn_comparison.tsv and
validation_distributions.tsv), a section on the errors as well:

  validation_errors_table_mqc.json        per sample and step: false negatives and false
                                          positives, with their median quality and length
                                          next to the true positives / true negatives, and
                                          the Kolmogorov-Smirnov distance D between them
  validation_dist_<measure>_mqc.json      read length, observed Q and true Q distributions
                                          of TP / FN / FP / TN, one view per sample and step
                                          (share of each group's reads per bin)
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


GROUP_COLOURS = {"TP": "#2e7d32", "FN": "#ef6c00", "FP": "#c62828", "TN": "#1565c0"}
GROUP_NAMES = {
    "TP": "TP (reference read removed)",
    "FN": "FN (reference read kept)",
    "FP": "FP (sample read removed)",
    "TN": "TN (sample read kept)",
}
DISTS = [
    # measure, title, x label, log x, description
    ("length", "Validation errors: read length by outcome", "Read length (bp)", True,
     "Read length distribution of the reads each step removed and kept."),
    ("observed_q", "Validation errors: observed read accuracy by outcome",
     "Observed read accuracy (Phred Q of mean base error: 10 = 90%, 20 = 99%)", False,
     "Distribution of mean base quality of the reads each step removed and kept."),
    ("true_q", "Validation errors: true read identity by outcome",
     "True read identity (Phred Q of simulated identity: 10 = 90%, 20 = 99%)", False,
     "Distribution of the identity the simulator gave each reference read (reference reads only)."),
]


def pairs(points):
    """{x: y} -> [[x, y], ...] sorted by x. JSON object keys are strings, which would be
    plotted in text order ("12.5" before "5.0"), so line data goes out as pairs."""
    return [[x, y] for x, y in sorted(points.items())]


def num(v):
    return None if v in (None, "", "NA") else float(v)


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def errors_table(rows):
    """One row per sample and step: FN and FP with their quality and length next to TP / TN."""
    table, order = {}, []
    for r in rows:
        if r.get("comparison") not in ("FN_vs_TP", "FP_vs_TN"):
            continue
        key = f"{r['sample']} · {r['step']}"
        if key not in table:
            table[key] = {}
            order.append(key)
        t = table[key]
        err, ok = r["comparison"].split("_vs_")
        m = r["measure"]
        if m == "length":
            n_err, n_ok = int(r["reads_error"]), int(r["reads_correct"])
            t[err], t[ok] = n_err, n_ok
            t[f"{err}_pct"] = round(100 * n_err / (n_err + n_ok), 3) if n_err + n_ok else None
        short = {"length": "len", "observed_q": "oq", "true_q": "tq"}[m]
        t[f"{err}_{short}"] = num(r["median_error"])
        t[f"{ok}_{short}"] = num(r["median_correct"])
        t[f"{err}_{short}_d"] = num(r["ks_d"])
    data = {k: {c: v for c, v in table[k].items() if v is not None} for k in order}

    def col(title, desc, fmt="{:,.1f}", **kw):
        return {"title": title, "description": desc, "format": fmt, **kw}

    headers = {
        "FN": col("FN", "Reference reads the step kept (missed)", "{:,.0f}", scale="Oranges"),
        "FN_pct": col("FN %", "Share of the reference reads entering the step that it kept", "{:,.2f}", suffix="%", max=100, scale="Oranges"),
        "FN_tq": col("FN true Q", "Median true identity (Q) of the missed reference reads"),
        "TP_tq": col("TP true Q", "Median true identity (Q) of the removed reference reads"),
        "FN_tq_d": col("D true Q", "Kolmogorov-Smirnov D, FN vs TP true identity (0 = same, 1 = no overlap)", "{:,.3f}", max=1, scale="Purples"),
        "FN_oq": col("FN obs Q", "Median observed accuracy (Q) of the missed reference reads"),
        "TP_oq": col("TP obs Q", "Median observed accuracy (Q) of the removed reference reads"),
        "FN_oq_d": col("D obs Q", "Kolmogorov-Smirnov D, FN vs TP observed accuracy", "{:,.3f}", max=1, scale="Purples"),
        "FN_len": col("FN length", "Median length of the missed reference reads", "{:,.0f}"),
        "TP_len": col("TP length", "Median length of the removed reference reads", "{:,.0f}"),
        "FN_len_d": col("D length", "Kolmogorov-Smirnov D, FN vs TP read length", "{:,.3f}", max=1, scale="Purples"),
        "FP": col("FP", "Sample reads the step removed", "{:,.0f}", scale="Reds"),
        "FP_pct": col("FP %", "Share of the sample reads entering the step that it removed", "{:,.3f}", suffix="%", scale="Reds"),
        "FP_oq": col("FP obs Q", "Median observed accuracy (Q) of the removed sample reads"),
        "TN_oq": col("TN obs Q", "Median observed accuracy (Q) of the kept sample reads"),
        "FP_oq_d": col("D obs Q ", "Kolmogorov-Smirnov D, FP vs TN observed accuracy", "{:,.3f}", max=1, scale="Purples"),
        "FP_len": col("FP length", "Median length of the removed sample reads", "{:,.0f}"),
        "TN_len": col("TN length", "Median length of the kept sample reads", "{:,.0f}"),
        "FP_len_d": col("D length ", "Kolmogorov-Smirnov D, FP vs TN read length", "{:,.3f}", max=1, scale="Purples"),
        "TP": col("TP", "Reference reads the step removed", "{:,.0f}", hidden=True),
        "TN": col("TN", "Sample reads the step kept", "{:,.0f}", hidden=True),
    }
    return {
        "id": "validation_errors_table",
        "section_name": "Validation errors: false negatives and false positives",
        "description": (
            "Per sample and step ('overall' = all steps together): the reference reads each step missed (FN) "
            "and the sample reads it removed (FP), with their median accuracy and length next to the reads it "
            "got right (TP, TN). D is the Kolmogorov-Smirnov distance between the two distributions: near 0 the "
            "errors look like the correct calls, near 1 they are a different population (for example all short "
            "or all low quality). The plots below show the full distributions."
        ),
        "plot_type": "table",
        "pconfig": {"id": "validation_errors_table_plot", "title": "Validation errors", "col1_header": "Sample · step",
                    "sort_rows": False},
        "headers": {k: v for k, v in headers.items() if any(k in d for d in data.values())},
        "data": data,
    }


def dist_plots(rows, min_reads):
    """One line graph per measure; a view per sample and step, a line per group."""
    out = []
    for measure, title, xlab, logx, desc in DISTS:
        views = {}
        for r in rows:
            if r.get("measure") != measure:
                continue
            lo, hi = float(r["bin_start"]), float(r["bin_end"])
            x = round((lo * hi) ** 0.5, 1) if logx and lo > 0 else (lo + hi) / 2
            view = views.setdefault(f"{r['sample']} · {r['step']}", {})
            view.setdefault(r["group"], {"n": 0, "pts": {}})
            view[r["group"]]["n"] += int(r["reads"])
            view[r["group"]]["pts"][x] = round(100 * float(r["fraction"]), 4)
        datasets, labels = [], []
        for name, groups in views.items():
            d = {GROUP_NAMES[g]: pairs(groups[g]["pts"])
                 for g in GROUP_NAMES if g in groups and groups[g]["n"] >= min_reads}
            if d:
                datasets.append(d)
                labels.append({"name": name, "ylab": "% of the group's reads"})
        if not datasets:
            continue
        fid = f"validation_dist_{measure}"
        out.append((fid, {
            "id": fid,
            "section_name": title,
            "description": desc + " Each line is one outcome group, as a share of that group's reads, so groups of "
                           "different sizes can be compared; use the buttons to pick a sample and step. "
                           f"Groups with fewer than {min_reads} reads are not shown.",
            "plot_type": "linegraph",
            "pconfig": {
                "id": fid + "_plot",
                "title": title,
                "xlab": xlab,
                "ylab": "% of the group's reads",
                "ymin": 0,
                "xsuffix": "",
                "ysuffix": "%",
                "xlog": logx,
                "data_labels": labels,
                "colors": {GROUP_NAMES[g]: c for g, c in GROUP_COLOURS.items()},
            },
            "data": datasets if len(datasets) > 1 else datasets[0],
        }))
    return out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("tsv", help="validation_by_accuracy.tsv")
    p.add_argument("--min-reads", type=int, default=10)
    p.add_argument("--comparison", help="validation_fp_fn_comparison.tsv")
    p.add_argument("--distributions", help="validation_distributions.tsv")
    a = p.parse_args(argv)

    rows = read_tsv(a.tsv)
    if a.comparison:
        cmp_rows = read_tsv(a.comparison)
        if cmp_rows:
            with open("validation_errors_table_mqc.json", "w") as fh:
                json.dump(errors_table(cmp_rows), fh, indent=1)
    if a.distributions:
        for fid, out in dist_plots(read_tsv(a.distributions), a.min_reads):
            with open(f"{fid}_mqc.json", "w") as fh:
                json.dump(out, fh, indent=1)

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
                "xsuffix": "",
                "tt_label": "Q{point.x}: {point.y:.3f}",
            },
            "data": {k: pairs(v) for k, v in sorted(data.items())},
        }
        with open(f"{fid}_mqc.json", "w") as fh:
            json.dump(out, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
