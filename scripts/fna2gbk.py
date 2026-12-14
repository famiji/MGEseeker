#!/usr/bin/env python3
"""把 FASTA + prodigal GFF + aragorn tRNA 转成 GenBank，供 PhiSpy / IntegronFinder / ICEfinder 使用。

用法:
    fna2gbk.py --fna genome.fna --gff genome.gff --out genome.gbk [--trna aragorn.tbl] [--prefix G]
"""
import argparse
import re
import sys

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, FeatureLocation
from Bio.SeqRecord import SeqRecord

CODON_TABLE = 11


def parse_gff(path):
    """返回 {contig: [(id, start0, end, strand, type)]}"""
    feats = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("#") or "\t" not in line:
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("CDS", "tRNA", "tmRNA", "rRNA"):
                continue
            attrs = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            gid = attrs.get("ID")
            if not gid:
                continue
            strand = 1 if f[6] == "+" else -1
            feats.setdefault(f[0], []).append(
                (gid, int(f[3]) - 1, int(f[4]), strand, f[2], attrs.get("product", ""))
            )
    return feats


def parse_aragorn(path):
    """解析 aragorn -o 报告：contig 名在 'N nucleotides in sequence' 的上一行。"""
    out = {}
    seq = None
    last_line = ""
    pending = None
    n_trna = 0
    with open(path, errors="ignore") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if re.search(r"\d+ nucleotides in sequence", line) and last_line.strip():
                seq = last_line.split()[0]
                pending = None
            m_type = re.match(r"^\s*(tRNA-\S+?)\(\S*\)\s*$", line)
            if m_type:
                pending = m_type.group(1)
            m_loc = re.search(r"Sequence\s+(c?)\[(\d+),(\d+)\]", line)
            if m_loc and seq and pending:
                flag, start, end = m_loc.groups()
                n_trna += 1
                out.setdefault(seq, []).append(
                    (f"{seq}_tRNA{n_trna}", int(start) - 1, int(end),
                     -1 if flag else 1, "tRNA", pending)
                )
                pending = None
            if line.strip():
                last_line = line
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fna", required=True)
    ap.add_argument("--gff", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--trna")
    ap.add_argument("--prefix", default="G")
    ap.add_argument("--products")
    args = ap.parse_args()

    products = {}
    if args.products:
        with open(args.products) as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) == 2:
                    products[parts[0]] = parts[1]

    gff = parse_gff(args.gff)
    trna = parse_aragorn(args.trna) if args.trna else {}

    records = []
    for rec in SeqIO.parse(args.fna, "fasta"):
        features = []
        entries = gff.get(rec.id, []) + trna.get(rec.id, [])
        entries.sort(key=lambda x: x[1])

        seqlen = len(rec.seq)
        for n, (gid, start, end, strand, ftype, product) in enumerate(entries, 1):
            product = product or products.get(gid, "")
            wrap = end < start  # 跨 origin（环状基因组）的 tRNA/CDS
            if wrap:
                loc = CompoundLocation([FeatureLocation(start, seqlen, strand=strand),
                                        FeatureLocation(0, end, strand=strand)])
            else:
                loc = FeatureLocation(start, end, strand=strand)
            feature = SeqFeature(loc, type=ftype)
            feature.qualifiers["locus_tag"] = [gid]
            feature.qualifiers["ID"] = [gid]
            if ftype == "CDS":
                seq = (rec.seq[start:] + rec.seq[:end]) if wrap else rec.seq[start:end]
                if strand == -1:
                    seq = seq.reverse_complement()
                try:
                    protein = str(Seq(str(seq)).translate(table=CODON_TABLE, cds=False))
                except Exception:
                    protein = ""
                if protein:
                    feature.qualifiers["translation"] = [protein.strip("*")]
                feature.qualifiers["product"] = [product or "hypothetical protein"]
            else:
                feature.qualifiers["product"] = [product or ftype]
            features.append(feature)

        new = SeqRecord(
            Seq(str(rec.seq).upper()),
            id=rec.id,
            name=rec.id[:16],
            description=rec.description or "",
            features=features,
            annotations={"molecule_type": "DNA", "source": "genome", "topology": "linear"},
        )
        records.append(new)

    SeqIO.write(records, args.out, "genbank")
    total = sum(len(r.features) for r in records)
    print(f"  {args.out}: {len(records)} 条序列，{total} 个特征", file=sys.stderr)


if __name__ == "__main__":
    main()
