#!/usr/bin/env python3
"""IS-associated antibiotic resistance genes (ISAbR-like).

Combines abricate ISfinder hits (isfinder.tsv) with AMRFinderPlus results
(<genome>.tsv) and reports AMR elements located within a given distance of an
insertion sequence on the same contig.

Usage:
    is_associated_arg.py --isfinder isfinder.tsv --amrfinder genome.tsv \
        [--distance 1000] [--genome NAME] [-o out.tsv]

Output columns:
    genome  contig  ARG  ARG_class  ARG_method  ARG_start  ARG_end  ARG_strand
    IS_gene  IS_start  IS_end  IS_strand  distance_bp  relation
`relation` is overlap / downstream / upstream relative to the IS orientation.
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
            hits.append({
                "contig": f[1], "start": start, "end": end,
                "strand": f[4], "gene": f[5],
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
                "strand": row.get("Strand", ""),
                "gene": row.get("Element symbol") or row.get("Element name", ""),
                "name": row.get("Element name", ""),
                "cls": row.get("Class", ""),
                "method": row.get("Method", ""),
            })
    return hits


def distance(a, b):
    """Gap in bp between two intervals (0 if they overlap)."""
    if a["end"] < b["start"]:
        return b["start"] - a["end"]
    if b["end"] < a["start"]:
        return a["start"] - b["end"]
    return 0


def relation(arg, is_hit):
    if distance(arg, is_hit) == 0:
        return "overlap"
    if is_hit["strand"] == "-":
        # IS on the reverse strand: downstream is to the left (lower coords)
        return "downstream" if arg["end"] < is_hit["start"] else "upstream"
    return "downstream" if arg["start"] > is_hit["end"] else "upstream"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--isfinder", required=True)
    ap.add_argument("--amrfinder", required=True)
    ap.add_argument("--distance", type=int, default=1000,
                    help="max distance (bp) between IS and AMR element [1000]")
    ap.add_argument("--genome", default="",
                    help="genome name for the output column [basename of --amrfinder]")
    ap.add_argument("-o", "--out", default="-")
    args = ap.parse_args()

    genome = args.genome or args.amrfinder.rsplit("/", 1)[-1].rsplit(".", 1)[0]
    is_hits = read_isfinder(args.isfinder)
    amr_hits = read_amrfinder(args.amrfinder)

    by_contig = {}
    for h in is_hits:
        by_contig.setdefault(h["contig"], []).append(h)

    pairs = []
    for arg in amr_hits:
        for is_hit in by_contig.get(arg["contig"], []):
            d = distance(arg, is_hit)
            if d <= args.distance:
                pairs.append((d, arg, is_hit))
    pairs.sort(key=lambda x: (x[1]["contig"], x[1]["start"], x[0]))

    out = sys.stdout if args.out == "-" else open(args.out, "w", newline="")
    cols = ["genome", "contig", "ARG", "ARG_class", "ARG_method", "ARG_start",
            "ARG_end", "ARG_strand", "IS_gene", "IS_start", "IS_end",
            "IS_strand", "distance_bp", "relation"]
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(cols)
    for d, arg, is_hit in pairs:
        w.writerow([genome, arg["contig"], arg["gene"], arg["cls"],
                    arg["method"], arg["start"], arg["end"], arg["strand"],
                    is_hit["gene"], is_hit["start"], is_hit["end"],
                    is_hit["strand"], d, relation(arg, is_hit)])
    if out is not sys.stdout:
        out.close()

    print(f"{genome}: {len(amr_hits)} AMR hits, {len(is_hits)} IS hits, "
          f"{len(pairs)} associated pairs (<= {args.distance} bp)",
          file=sys.stderr)


if __name__ == "__main__":
    main()
