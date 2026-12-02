#!/usr/bin/env python3
"""
Turn kraken2-server client output into what the kraken2 removal step expects.

kraken2_client classifies one sequence file and has no paired mode, so for paired-end
samples both mates are sent in one file with their read ids suffixed (MATE1_SUFFIX /
MATE2_SUFFIX). This script then:

  * writes one kraken2-style line per fragment, with the original read id. For a pair, the
    fragment is assigned to a mate's taxon that lies in --taxids (children included) if either
    mate has one, so a pair is removed if EITHER mate is assigned to the reference (the rule
    every removal step follows); otherwise to the first classified mate's taxon.
  * writes a clean kraken2 report: only the standard report rows, without the header and
    summary lines the server adds, so KrakenTools and the summary table can read it.

The report counts what the server classified, so for paired-end samples it counts mates.
"""

import argparse
import sys

MATE1_SUFFIX = "__k2mate1"
MATE2_SUFFIX = "__k2mate2"


def report_rows(path):
    """Standard kraken2 report rows (6 columns, or 8 with minimizer data)."""
    rows = []
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) not in (6, 8):
                continue
            try:
                int(parts[1])
                int(parts[-2])
            except ValueError:
                continue  # header or summary line
            rows.append(parts)
    return rows


def descendants(rows, targets):
    """Taxids in the report that are a target or below one (depth from name indentation)."""
    hit, stack = set(), []  # stack of (depth, taxid, inside_target)
    for parts in rows:
        name, taxid = parts[-1], parts[-2].strip()
        depth = (len(name) - len(name.lstrip(" "))) // 2
        while stack and stack[-1][0] >= depth:
            stack.pop()
        inside = taxid in targets or (stack[-1][2] if stack else False)
        stack.append((depth, taxid, inside))
        if inside:
            hit.add(taxid)
    return hit | set(targets)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--assignments", required=True, help="kraken2_client stdout")
    p.add_argument("--report", required=True, help="kraken2_client --report file")
    p.add_argument("--taxids", required=True, help="reference taxids, space or comma separated")
    p.add_argument("--paired", action="store_true")
    p.add_argument("--out-assignments", required=True)
    p.add_argument("--out-report", required=True)
    a = p.parse_args(argv)

    rows = report_rows(a.report)
    if not rows:
        sys.exit(f"No kraken2 report rows found in {a.report}: did the server return a report?")
    with open(a.out_report, "w") as out:
        for parts in rows:
            out.write("\t".join(parts) + "\n")

    target = descendants(rows, set(a.taxids.replace(",", " ").split()))

    with open(a.assignments) as src, open(a.out_assignments, "w") as out:
        if not a.paired:
            for line in src:
                if line.startswith(("C\t", "U\t")):
                    out.write(line)
            return 0

        pairs, order = {}, []
        for line in src:
            if not line.startswith(("C\t", "U\t")):
                continue
            cols = line.rstrip("\n").split("\t")
            rid = cols[1]
            for mate, suffix in ((0, MATE1_SUFFIX), (1, MATE2_SUFFIX)):
                if rid.endswith(suffix):
                    rid = rid[: -len(suffix)]
                    break
            else:
                sys.exit(f"Read id without a mate suffix in paired-end output: {cols[1]}")
            if rid.endswith(("/1", "/2")):  # KrakenTools matches mates without /1 /2
                rid = rid[:-2]
            if rid not in pairs:
                pairs[rid] = [None, None]
                order.append(rid)
            pairs[rid][mate] = cols

        for rid in order:
            mates = [m for m in pairs[rid] if m is not None]
            in_target = [m for m in mates if m[0] == "C" and m[2].strip() in target]
            classified = [m for m in mates if m[0] == "C"]
            pick = (in_target or classified or mates)[0]
            length = "|".join(m[3] for m in mates)
            hits = " |:| ".join(m[4] if len(m) > 4 else "" for m in mates)
            out.write("\t".join([pick[0], rid, pick[2], length, hits]) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
