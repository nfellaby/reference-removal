#!/usr/bin/env python3
"""
Validation metrics stratified by read accuracy, for one spiked sample.

Every read entering removal (the qc stage, or raw with --skip_qc) gets:

  observed accuracy   from its base qualities: mean error probability
                      e = mean(10^(-Q/10)), shown as Q = -10 log10(e). Available for every
                      read, synthetic (SYNREF_) and background, so TP/FN/FP/TN can all be binned.
  true identity       from the simulator, synthetic reads only:
                        Badread  read_identity=NN.N% in the header
                        wgsim    sequencing-error count in the read name
                                 (<contig>_<start>_<end>_<e1>:<s1>:<i1>_<e2>:<s2>:<i2>_<id>)
                        PBSIM3   matches / alignment columns in the .maf.gz (--maf)
                      also shown on the Q scale, Q = -10 log10(1 - identity).

Then, for each removal step in the order it ran, the reads entering it are split into
accuracy bins (--bins, Phred edges) and counted:
  TP = synthetic removed   FN = synthetic kept   FP = background removed   TN = background kept

Read presence at each stage comes from --stage-names (STAGE=FILE, one read name per line,
gzip ok, paired mates share a name). Counts are reads: each mate of a pair counts once.

Outputs
  --output         one row per step x measure x bin (plus 'overall', all steps together)
  --group-quality  per step and group (TP/FN/FP/TN): read count, observed Q and length
                   quartiles, true identity quartiles (synthetic groups)
  --distributions  per step, group and measure (length, observed_q, true_q): a histogram,
                   reads and share of the group's reads per bin. Q bins are 1 Q wide; length
                   bins are log-spaced, 20 per tenfold (each about 12% wide)
  --comparison     per step: false negatives against true positives (the reference reads a
                   step missed against those it removed) and false positives against true
                   negatives (the sample reads it removed against those it kept), for each
                   measure: read counts, medians, the difference of the medians and the
                   two-sample Kolmogorov-Smirnov distance D (0 = same distribution, 1 = no overlap)
"""

import argparse
import csv
import gzip
import math
import re
import shutil
import subprocess
import sys

REMOVAL_STEPS = ["deacon", "diamond", "kraken2", "minimap2"]
SYN = "SYNREF_"
BADREAD_ID = re.compile(r"read_identity=([0-9.]+)%")
WGSIM_NAME = re.compile(r"_(\d+):(\d+):(\d+)_(\d+):(\d+):(\d+)_[0-9a-f]+$")


def opener(path, binary=False):
    """Text (or bytes) lines of a plain or gzipped file; gzip is decompressed by a separate
    `gzip -dc` process when available, which is several times faster than Python's gzip."""
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic != b"\x1f\x8b":
        return open(path, "rb" if binary else "r")
    if shutil.which("gzip"):
        proc = subprocess.Popen(["gzip", "-dc", path], stdout=subprocess.PIPE, bufsize=1 << 20)
        return proc.stdout if binary else open(proc.stdout.fileno(), "r", closefd=False)
    return gzip.open(path, "rb" if binary else "rt")


def base_name(name):
    """First word of the header, without a /1 or /2 mate suffix."""
    name = name.split()[0]
    return name[:-2] if name.endswith(("/1", "/2")) else name


def phred_q(err):
    return 60.0 if err <= 1e-6 else -10 * math.log10(err)


# error probability for each quality byte (Phred+33)
ERR = [10 ** (-(i - 33) / 10) if i >= 33 else 1.0 for i in range(256)]


def observed_q(qual):
    """qual: bytes. Q of the mean error probability."""
    return phred_q(sum(map(ERR.__getitem__, qual)) / len(qual)) if qual else None


def read_maf(paths):
    """PBSIM3 .maf(.gz): read name -> identity (matches / alignment columns)."""
    ident = {}
    for path in paths:
        with opener(path) as fh:
            ref = None
            for line in fh:
                if not line.startswith("s "):
                    ref = None if line.startswith("a") else ref
                    continue
                f = line.split()
                if ref is None:
                    ref = f[6].upper()
                    continue
                read = f[6].upper()
                cols = len(read)
                if cols and cols == len(ref):
                    # matching columns = zero bytes of ref XOR read (fast, C-level)
                    x = (int.from_bytes(ref.encode(), "big") ^ int.from_bytes(read.encode(), "big")).to_bytes(cols, "big")
                    ident[f[1]] = x.count(0) / cols
                else:
                    ident[f[1]] = None
                ref = None
    return ident


def true_identity(header, length, mate, maf):
    name = header.split()[0][len(SYN):]
    m = BADREAD_ID.search(header)
    if m:
        return float(m.group(1)) / 100
    stripped = name[:-2] if name.endswith(("/1", "/2")) else name
    m = WGSIM_NAME.search(stripped)
    if m and length:
        errors = int(m.group(1) if mate == 1 else m.group(4))
        return 1 - errors / length
    for key in (name, stripped):
        if key in maf:
            return maf[key]
    return None


def read_entry(files, maf):
    """Reads entering removal: [(key, synthetic, observed_q, true_q, length)]."""
    reads = []
    for mate, path in enumerate(files, start=1):
        with opener(path, binary=True) as fh:
            while True:
                header = fh.readline()
                if not header:
                    break
                length = len(fh.readline().rstrip(b"\r\n"))
                fh.readline()
                qual = fh.readline().rstrip(b"\r\n")
                syn = header.startswith(b"@" + SYN.encode())
                header = header[1:].rstrip(b"\r\n").decode()
                name = base_name(header)
                tid = true_identity(header, length, mate, maf) if syn else None
                tq = phred_q(1 - tid) if tid is not None else None
                reads.append(((name, mate), syn, observed_q(qual), tq, length))
    return reads


def read_names(path):
    with opener(path) as fh:
        return {base_name(line.strip()) for line in fh if line.strip()}


def bin_label(q, edges):
    if q is None:
        return "NA"
    for lo, hi in zip(edges, edges[1:]):
        if lo <= q < hi:
            return f"Q{lo:g}-{hi:g}"
    return f"Q{edges[-1]:g}+" if q >= edges[-1] else f"<Q{edges[0]:g}"


def bin_order(edges):
    return [f"<Q{edges[0]:g}"] + [f"Q{lo:g}-{hi:g}" for lo, hi in zip(edges, edges[1:])] + [f"Q{edges[-1]:g}+", "NA"]


def acc_range(label):
    """'Q15-20' -> '96.84-99.00%' (accuracy equivalent of the bin)."""
    m = re.match(r"^Q([0-9.]+)-([0-9.]+)$", label)
    if m:
        lo, hi = (100 * (1 - 10 ** (-float(x) / 10)) for x in m.groups())
        return f"{lo:.2f}-{hi:.2f}%"
    m = re.match(r"^Q([0-9.]+)\+$", label)
    if m:
        return f">={100 * (1 - 10 ** (-float(m.group(1)) / 10)):.2f}%"
    m = re.match(r"^<Q([0-9.]+)$", label)
    if m:
        return f"<{100 * (1 - 10 ** (-float(m.group(1)) / 10)):.2f}%"
    return "NA"


def hist_bin(measure, value):
    """(start, end) of the histogram bin holding value."""
    if measure == "length":
        if value < 1:
            return (0, 1)
        k = math.floor(math.log10(value) * LEN_BINS_PER_DECADE + 1e-9)
        return tuple(round(10 ** (x / LEN_BINS_PER_DECADE)) for x in (k, k + 1))
    k = math.floor(value)
    return (k, k + 1)


LEN_BINS_PER_DECADE = 20


def ks_distance(a, b):
    """Two-sample Kolmogorov-Smirnov D: largest gap between the two empirical CDFs."""
    a, b = sorted(a), sorted(b)
    na, nb = len(a), len(b)
    if not na or not nb:
        return None
    i = j = 0
    d = 0.0
    while i < na and j < nb:
        x = a[i] if a[i] <= b[j] else b[j]
        while i < na and a[i] == x:
            i += 1
        while j < nb and b[j] == x:
            j += 1
        d = max(d, abs(i / na - j / nb))
    return round(d, 4)


def median(values):
    return quartiles(values)[1]


def ratio(a, b):
    return round(a / b, 6) if b else None


def quartiles(values):
    v = sorted(x for x in values if x is not None)
    if not v:
        return (None, None, None)
    def q(p):
        k = (len(v) - 1) * p
        lo, hi = math.floor(k), math.ceil(k)
        return round(v[lo] + (v[hi] - v[lo]) * (k - lo), 3)
    return (q(0.25), q(0.5), q(0.75))


COLUMNS = [
    "sample", "platform", "layout", "tools", "step", "measure", "bin", "accuracy_range",
    "synthetic_in", "background_in", "TP", "FN", "FP", "TN",
    "sensitivity", "specificity", "precision", "false_positive_rate",
]
GQ_COLUMNS = [
    "sample", "platform", "layout", "tools", "step", "group", "reads",
    "observed_q_p25", "observed_q_median", "observed_q_p75",
    "true_q_p25", "true_q_median", "true_q_p75",
    "length_p25", "length_median", "length_p75",
]
DIST_COLUMNS = [
    "sample", "platform", "layout", "tools", "step", "group", "measure",
    "bin_start", "bin_end", "reads", "fraction",
]
CMP_COLUMNS = [
    "sample", "platform", "layout", "tools", "step", "comparison", "measure",
    "reads_error", "reads_correct", "median_error", "median_correct", "median_difference", "ks_d",
]
# measure -> index in a read tuple
MEASURES = (("length", 4), ("observed_q", 2), ("true_q", 3))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", required=True)
    p.add_argument("--platform", required=True)
    p.add_argument("--layout", required=True, choices=["single", "paired"])
    p.add_argument("--tools", required=True)
    p.add_argument("--entry-reads", required=True, nargs="+", help="FASTQ(s) entering removal (R1 R2 for pairs)")
    p.add_argument("--stage-names", required=True, nargs="+", metavar="STAGE=FILE",
                   help="entry stage first, then each removal step in run order")
    p.add_argument("--maf", nargs="*", default=[], help="PBSIM3 .maf(.gz) for true identity")
    p.add_argument("--bins", default="0,10,15,20,25,30", help="Phred bin edges")
    p.add_argument("-o", "--output", required=True)
    p.add_argument("--group-quality", required=True)
    p.add_argument("--distributions", required=True)
    p.add_argument("--comparison", required=True)
    a = p.parse_args(argv)

    edges = sorted(float(x) for x in a.bins.split(","))
    stages = []
    for item in a.stage_names:
        stage, _, path = item.partition("=")
        if not path:
            p.error(f"--stage-names: bad item '{item}'")
        stages.append((stage, path))
    if len(stages) < 2:
        p.error("--stage-names needs the entry stage and at least one removal step")

    maf = read_maf(a.maf) if a.maf else {}
    # bin labels worked out once per read, not once per step
    reads = [r + (bin_label(r[2], edges), bin_label(r[3], edges)) for r in read_entry(sorted(a.entry_reads), maf)]
    present = {s: read_names(path) for s, path in stages}

    base = {"sample": a.sample, "platform": a.platform, "layout": a.layout, "tools": a.tools}
    rows, gq_rows, dist_rows, cmp_rows = [], [], [], []
    order = bin_order(edges)

    def score(step, before, after):
        entering = [r for r in reads if r[0][0] in present[before]]
        groups = {"TP": [], "FN": [], "FP": [], "TN": []}
        for r in entering:
            kept = r[0][0] in present[after]
            groups[("FN" if kept else "TP") if r[1] else ("TN" if kept else "FP")].append(r)
        for measure, idx in (("observed_q", 5), ("true_q", 6)):
            counts = {}
            for g, rs in groups.items():
                for r in rs:
                    if measure == "true_q" and not r[1]:
                        continue
                    counts.setdefault(r[idx], dict.fromkeys(groups, 0))[g] += 1
            for b in order:
                if b not in counts:
                    continue
                c = counts[b]
                syn_in, bg_in = c["TP"] + c["FN"], c["FP"] + c["TN"]
                rows.append({**base, "step": step, "measure": measure, "bin": b,
                             "accuracy_range": acc_range(b),
                             "synthetic_in": syn_in, "background_in": bg_in if measure == "observed_q" else None,
                             "TP": c["TP"], "FN": c["FN"],
                             "FP": c["FP"] if measure == "observed_q" else None,
                             "TN": c["TN"] if measure == "observed_q" else None,
                             "sensitivity": ratio(c["TP"], syn_in),
                             "specificity": ratio(c["TN"], bg_in) if measure == "observed_q" else None,
                             "precision": ratio(c["TP"], c["TP"] + c["FP"]) if measure == "observed_q" else None,
                             "false_positive_rate": ratio(c["FP"], bg_in) if measure == "observed_q" else None})
        for g, rs in groups.items():
            oq, tq, ln = quartiles([r[2] for r in rs]), quartiles([r[3] for r in rs]), quartiles([r[4] for r in rs])
            gq_rows.append({**base, "step": step, "group": g, "reads": len(rs),
                            "observed_q_p25": oq[0], "observed_q_median": oq[1], "observed_q_p75": oq[2],
                            "true_q_p25": tq[0], "true_q_median": tq[1], "true_q_p75": tq[2],
                            "length_p25": ln[0], "length_median": ln[1], "length_p75": ln[2]})
        for measure, idx in MEASURES:
            for g, rs in groups.items():
                values = [r[idx] for r in rs if r[idx] is not None]
                hist = {}
                for v in values:
                    b = hist_bin(measure, v)
                    hist[b] = hist.get(b, 0) + 1
                for (lo, hi), n in sorted(hist.items()):
                    dist_rows.append({**base, "step": step, "group": g, "measure": measure,
                                      "bin_start": lo, "bin_end": hi, "reads": n,
                                      "fraction": round(n / len(values), 6)})
            for comparison, err, ok in (("FN_vs_TP", "FN", "TP"), ("FP_vs_TN", "FP", "TN")):
                ve = [r[idx] for r in groups[err] if r[idx] is not None]
                vo = [r[idx] for r in groups[ok] if r[idx] is not None]
                if not ve and not vo:
                    continue
                me, mo = median(ve), median(vo)
                cmp_rows.append({**base, "step": step, "comparison": comparison, "measure": measure,
                                 "reads_error": len(ve), "reads_correct": len(vo),
                                 "median_error": me, "median_correct": mo,
                                 "median_difference": round(me - mo, 3) if me is not None and mo is not None else None,
                                 "ks_d": ks_distance(ve, vo)})

    for (before, _), (step, _) in zip(stages, stages[1:]):
        score(step, before, step)
    score("overall", stages[0][0], stages[-1][0])

    for path, cols, data in ((a.output, COLUMNS, rows), (a.group_quality, GQ_COLUMNS, gq_rows),
                             (a.distributions, DIST_COLUMNS, dist_rows), (a.comparison, CMP_COLUMNS, cmp_rows)):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
            w.writeheader()
            for r in data:
                w.writerow({k: ("NA" if r.get(k) is None else r[k]) for k in cols})
    return 0


if __name__ == "__main__":
    sys.exit(main())
