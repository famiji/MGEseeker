#!/usr/bin/env python3
"""Composite transposon heuristic from ISfinder hits.

A composite transposon is a pair of IS copies (same family, same orientation)
within a short distance that flank a cargo region. This script pairs IS hits
from an abricate ISfinder table (no extra database or alignment needed).

Usage:
    composite_transposon.py --isfinder isfinder.tsv \
        [--min-gap 2000] [--max-gap 30000] [--genome NAME] [-o out.tsv]

Output columns:
    genome  contig  IS_family  IS_strand  left_gene  left_start  left_end
    right_gene  right_start  right_end  gap_bp  span_bp
"""
import argparse
import csv
import sys


def read_isfinder(path):
    hits = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            try:
                start, end = int(f[2]), int(f[3])
            except ValueError:
                continue
            family = f[14] if len(f) > 14 and f[14] else ""
            hits.append({
                "contig": f[1], "start": start, "end": end,
                "strand": f[4], "gene": f[5], "family": family,
            })
    return hits


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--isfinder", required=True)
    ap.add_argument("--min-gap", type=int, default=2000,
                    help="minimum gap between the two IS copies [2000 bp]")
    ap.add_argument("--max-gap", type=int, default=30000,
                    help="maximum gap between the two IS copies [30000 bp]")
    ap.add_argument("--genome", default="")
    ap.add_argument("-o", "--out", default="-")
    args = ap.parse_args()

    genome = args.genome or args.isfinder.rsplit("/", 1)[-1].rsplit(".", 1)[0]
    is_hits = read_isfinder(args.isfinder)

    is_by_contig = {}
    for h in is_hits:
        is_by_contig.setdefault(h["contig"], []).append(h)

    pairs = []
    for contig, hits in is_by_contig.items():
        hits = sorted(hits, key=lambda h: (h["start"], h["end"]))
        for i in range(len(hits)):
            for j in range(i + 1, len(hits)):
                left, right = hits[i], hits[j]
                if left["strand"] != right["strand"]:
                    continue
                if not left["family"] or left["family"] != right["family"]:
                    continue
                gap = right["start"] - left["end"]
                if gap < args.min_gap or gap > args.max_gap:
                    continue
                pairs.append((left, right, gap))

    pairs.sort(key=lambda x: (x[0]["contig"], x[0]["start"]))

    out = sys.stdout if args.out == "-" else open(args.out, "w", newline="")
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(["genome", "contig", "IS_family", "IS_strand", "left_gene",
                "left_start", "left_end", "right_gene", "right_start",
                "right_end", "gap_bp", "span_bp"])
    for left, right, gap in pairs:
        w.writerow([genome, left["contig"], left["family"], left["strand"],
                    left["gene"], left["start"], left["end"],
                    right["gene"], right["start"], right["end"],
                    gap, right["end"] - left["start"]])
    if out is not sys.stdout:
        out.close()

    print(f"{genome}: {len(is_hits)} IS hits, {len(pairs)} same-family/same-strand "
          f"IS pairs ({args.min_gap}-{args.max_gap} bp gap)", file=sys.stderr)


if __name__ == "__main__":
    main()
