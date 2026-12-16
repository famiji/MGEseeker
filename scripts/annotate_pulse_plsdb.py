#!/usr/bin/env python3
"""Append PLSDB metadata classification columns to a Pulse plasmid TSV.

Reads pulse.tsv and writes plasmid_typing.tsv with original columns plus
PLSDB (typing.csv / plasmidfinder.csv) classification fields.
"""
import argparse
import os
import sqlite3
import sys


def norm_acc(a):
    a = (a or "").strip()
    if a.startswith("ref|"):
        a = a[4:]
    elif a.startswith("gb|"):
        a = a[3:]
    return a.strip("|").split("|")[0]


EXTRA = [
    "plsdb_acc",
    "plsdb_rep_type",
    "plsdb_rep_type_accession",
    "plsdb_relaxase_type",
    "plsdb_mpf_type",
    "plsdb_orit_type",
    "plsdb_mobility",
    "plsdb_pmlst_scheme",
    "plsdb_pmlst_st",
    "plsdb_pmlst_alleles",
    "plsdb_cluster_primary",
    "plsdb_cluster_secondary",
    "plsdb_host_range_rank",
    "plsdb_host_range_name",
    "plsdb_plasmidfinder",
    "plsdb_type",
    "plsdb_type_source",
]


def norm_type_set(s):
    toks = set()
    for x in (s or "").replace(";", ",").split(","):
        x = x.strip()
        if x:
            toks.add(x)
    return ";".join(sorted(toks))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pulse", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--db", required=True)
    args = ap.parse_args()
    if not os.path.exists(args.pulse):
        sys.exit(f"missing pulse table: {args.pulse}")
    if not os.path.exists(args.db):
        sys.exit(f"missing PLSDB typing sqlite: {args.db} (run build_plsdb_typing_db.py)")

    con = sqlite3.connect(f"file:{args.db}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    cur = con.cursor()
    cache = {}

    def get_meta(acc):
        if acc in cache:
            return cache[acc]
        t = cur.execute("SELECT * FROM typing WHERE acc=?", (acc,)).fetchone()
        pf = cur.execute("SELECT typing FROM plasmidfinder WHERE acc=?", (acc,)).fetchone()
        pf_typing = (pf["typing"] if pf else "") or ""
        if t is None:
            res = ("", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "not_found")
        else:
            rep_raw = (t["rep_type"] if t else "") or ""
            pf_clean = norm_type_set(pf_typing)
            primary = ((t["primary_cluster_id"] if t else "") or "").strip()
            # Universal plasmid type: MOB-cluster primary cluster ID (100% of PLSDB refs).
            ptype = primary
            src = "mob_cluster_primary" if primary else "missing_mob_cluster"
            res = (
                acc,
                rep_raw,
                (t["rep_type_accession"] if t else "") or "",
                (t["relaxase_type"] if t else "") or "",
                (t["mpf_type"] if t else "") or "",
                (t["orit_type"] if t else "") or "",
                (t["predicted_mobility"] if t else "") or "",
                (t["pmlst_scheme"] if t else "") or "",
                (t["pmlst_st"] if t else "") or "",
                (t["pmlst_alleles"] if t else "") or "",
                (t["primary_cluster_id"] if t else "") or "",
                (t["secondary_cluster_id"] if t else "") or "",
                (t["host_range_rank"] if t else "") or "",
                (t["host_range_name"] if t else "") or "",
                pf_clean,
                ptype,
                src,
            )
        cache[acc] = res
        return res

    out_tmp = args.out + f".tmp.{os.getpid()}"
    with open(args.pulse, newline="") as fi, open(out_tmp, "w", newline="") as fo:
        header_line = fi.readline()
        if not header_line:
            fo.write("\t".join(EXTRA) + "\n")
            os.replace(out_tmp, args.out)
            return
        header = header_line.rstrip("\n").split("\t")
        fo.write("\t".join(header + EXTRA) + "\n")
        if not header_line.startswith("#"):
            # no data header? treat as header anyway
            pass
        hnorm = [h.lstrip("#") for h in header]
        try:
            acc_idx = hnorm.index("ACCESSION")
        except ValueError:
            acc_idx = 2 if len(header) > 2 else None
        try:
            pl_idx = hnorm.index("PLASMID")
        except ValueError:
            pl_idx = 1 if len(header) > 1 else None
        for line in fi:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < len(header):
                parts += [""] * (len(header) - len(parts))
            raw_acc = ""
            if acc_idx is not None and acc_idx < len(parts):
                raw_acc = parts[acc_idx].strip()
            if not raw_acc and pl_idx is not None and pl_idx < len(parts):
                raw_acc = parts[pl_idx].strip()
            acc = norm_acc(raw_acc)
            meta = get_meta(acc) if acc else ("",) * (len(EXTRA) - 1) + ("not_found",)
            fo.write("\t".join(parts + list(meta)) + "\n")
    os.replace(out_tmp, args.out)
    con.close()


if __name__ == "__main__":
    main()
