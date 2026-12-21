#!/usr/bin/env python3
"""Composite transposon heuristic wrapper delegating to mgeseeker.composite_tn."""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from mgeseeker.composite_tn import find_composite_transposons  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description="Pair same-family, same-strand ISfinder hits.")
    ap.add_argument("--isfinder", required=True)
    ap.add_argument("--min-gap", type=int, default=2000)
    ap.add_argument("--max-gap", type=int, default=30000)
    ap.add_argument("--genome", default="")
    ap.add_argument("-o", "--out", default="-")
    args = ap.parse_args()
    genome = args.genome or os.path.basename(args.isfinder).rsplit(".", 1)[0]
    find_composite_transposons(
        args.isfinder,
        genome=genome,
        out_path=args.out,
        min_gap=args.min_gap,
        max_gap=args.max_gap,
    )


if __name__ == "__main__":
    main()
