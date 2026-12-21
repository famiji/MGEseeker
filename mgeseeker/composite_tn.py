"""Composite transposon heuristic from abricate ISfinder hits."""

from __future__ import annotations

import csv
import sys
from pathlib import Path

COLUMNS = [
    "genome",
    "contig",
    "IS_family",
    "IS_strand",
    "left_gene",
    "left_start",
    "left_end",
    "right_gene",
    "right_start",
    "right_end",
    "gap_bp",
    "span_bp",
]


def read_isfinder(path: Path | str) -> list[dict]:
    hits: list[dict] = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                continue
            try:
                start, end = int(fields[2]), int(fields[3])
            except ValueError:
                continue
            family = fields[14] if len(fields) > 14 and fields[14] else ""
            hits.append(
                {
                    "contig": fields[1],
                    "start": start,
                    "end": end,
                    "strand": fields[4],
                    "gene": fields[5],
                    "family": family,
                }
            )
    return hits


def find_composite_transposons(
    isfinder_path: Path | str,
    genome: str,
    out_path: Path | str | None = None,
    min_gap: int = 2000,
    max_gap: int = 30000,
) -> list[dict]:
    is_hits = read_isfinder(isfinder_path)
    by_contig: dict[str, list[dict]] = {}
    for hit in is_hits:
        by_contig.setdefault(hit["contig"], []).append(hit)

    rows: list[dict] = []
    for contig, hits in by_contig.items():
        hits.sort(key=lambda h: (h["start"], h["end"]))
        for i in range(len(hits)):
            for j in range(i + 1, len(hits)):
                left, right = hits[i], hits[j]
                if left["strand"] != right["strand"]:
                    continue
                if not left["family"] or left["family"] != right["family"]:
                    continue
                gap = right["start"] - left["end"]
                if gap < min_gap or gap > max_gap:
                    continue
                rows.append(
                    {
                        "genome": genome,
                        "contig": contig,
                        "IS_family": left["family"],
                        "IS_strand": left["strand"],
                        "left_gene": left["gene"],
                        "left_start": left["start"],
                        "left_end": left["end"],
                        "right_gene": right["gene"],
                        "right_start": right["start"],
                        "right_end": right["end"],
                        "gap_bp": gap,
                        "span_bp": right["end"] - left["start"],
                    }
                )

    rows.sort(key=lambda r: (r["contig"], r["left_start"]))
    if out_path is None or str(out_path) == "-":
        writer = csv.DictWriter(sys.stdout, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    else:
        with open(out_path, "w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    print(
        f"{genome}: {len(is_hits)} IS hits, {len(rows)} same-family/same-strand "
        f"IS pairs ({min_gap}-{max_gap} bp gap)",
        file=sys.stderr,
    )
    return rows
