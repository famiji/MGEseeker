#!/usr/bin/env python3
"""Map pVOG DIAMOND blastp hits (on prodigal anno.faa) to prodigal GFF gene IDs.

Output TSV: gff_gene_id <TAB> product
Usage: pvog_annot.py anno.faa pvog_hits.tsv out_products.tsv
"""
import re
import sys

faa, hits, out = sys.argv[1:4]

best = {}
for line in open(hits):
    parts = line.rstrip("\n").split("\t")
    if len(parts) < 4:
        continue
    q, s, ev, bs = parts[:4]
    ev = float(ev)
    if q not in best or ev < best[q][1]:
        vog = s.split("-")[0]
        best[q] = (f"phage-related protein {vog}", ev)

n = 0
with open(faa) as fi, open(out, "w") as fo:
    for line in fi:
        if not line.startswith(">"):
            continue
        fields = line[1:].rstrip("\n").split(" # ")
        qseqid = fields[0]
        if qseqid not in best or len(fields) < 5:
            continue
        m = re.search(r"ID=([^;]+)", fields[4])
        if not m:
            continue
        fo.write(f"{m.group(1)}\t{best[qseqid][0]}\n")
        n += 1
print(f"pvog_annot: {n} CDS annotated", file=sys.stderr)
