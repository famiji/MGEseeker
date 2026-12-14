#!/usr/bin/env python3
"""Composite transposon heuristic from ISfinder hits (+ AMRFinderPlus cargo).

A composite transposon is a pair of IS copies (same family, same orientation)
within a short distance that flank a cargo region. This script pairs IS hits
from an abricate ISfinder table and annotates the cargo with AMR elements
taken from an existing AMRFinderPlus result TSV (nothing is re-run).

Usage:
    composite_transposon.py --isfinder isfinder.tsv --amrfinder genome.tsv \
        [--min-gap 2000] [--max-gap 30000] [--only-arg] [--genome NAME] [-o out.tsv]

Output columns:
    genome  contig  IS_family  IS_strand  left_gene  left_start  left_end
    right_gene  right_start  right_end  gap_bp  span_bp  n_AMR  AMR_genes  AMR_classes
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


def read_amrfinder(path):
    hits = []
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("Type") != "AMR":
                continue
            try:
                a, b = int(row["Start"]), int(row["Stop"])
            except (TypeError, ValueError, KeyError):
                continue
            hits.append({
                "contig": row.get("Contig id", ""),
                "start": min(a, b), "end": max(a, b),
                "gene": row.get("Element symbol") or row.get("Element name", ""),
                "cls": row.get("Class", ""),
            })
    return hits


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--isfinder", required=True)
    ap.add_argument("--amrfinder", required=True)
    ap.add_argument("--min-gap", type=int, default=2000,
                    help="minimum gap between the two IS copies [2000 bp]")
    ap.add_argument("--max-gap", type=int, default=30000,
                    help="maximum gap between the two IS copies [30000 bp]")
    ap.add_argument("--only-arg", action="store_true",
                    help="report only pairs whose cargo contains an AMR gene")
    ap.add_argument("--genome", default="")
    ap.add_argument("-o", "--out", default="-")
    args = ap.parse_args()

    genome = args.genome or args.amrfinder.rsplit("/", 1)[-1].rsplit(".", 1)[0]
    is_hits = read_isfinder(args.isfinder)
    amr_hits = read_amrfinder(args.amrfinder)

    is_by_contig = {}
    for h in is_hits:
        is_by_contig.setdefault(h["contig"], []).append(h)
    amr_by_contig = {}
    for a in amr_hits:
        amr_by_contig.setdefault(a["contig"], []).append(a)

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
                cargo = [a for a in amr_by_contig.get(contig, [])
                         if a["end"] >= left["end"] and a["start"] <= right["start"]]
                if args.only_arg and not cargo:
                    continue
                pairs.append((left, right, gap, cargo))

    pairs.sort(key=lambda x: (x[0]["contig"], x[0]["start"]))

    out = sys.stdout if args.out == "-" else open(args.out, "w", newline="")
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(["genome", "contig", "IS_family", "IS_strand", "left_gene",
                "left_start", "left_end", "right_gene", "right_start",
                "right_end", "gap_bp", "span_bp", "n_AMR", "AMR_genes",
                "AMR_classes"])
    for left, right, gap, cargo in pairs:
        genes = ";".join(sorted({c["gene"] for c in cargo if c["gene"]}))
        classes = ";".join(sorted({c["cls"] for c in cargo if c["cls"]}))
        w.writerow([genome, left["contig"], left["family"], left["strand"],
                    left["gene"], left["start"], left["end"],
                    right["gene"], right["start"], right["end"],
                    gap, right["end"] - left["start"], len(cargo), genes, classes])
    if out is not sys.stdout:
        out.close()

    n_arg = sum(1 for p in pairs if p[3])
    print(f"{genome}: {len(is_hits)} IS hits, {len(pairs)} same-family/same-strand "
          f"IS pairs ({args.min_gap}-{args.max_gap} bp gap), {n_arg} with AMR cargo",
          file=sys.stderr)


if __name__ == "__main__":
    main()
