#!/usr/bin/env python3
"""Build a compact SQLite lookup from PLSDB typing.csv + plasmidfinder.csv.

This lets the per-genome pipeline annotate pulse.tsv without re-reading the
large metadata CSVs on every genome.
"""
import argparse
import csv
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--meta-dir", required=True)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    meta = args.meta_dir
    out = args.out or os.path.join(meta, "plsdb_typing.sqlite")
    tmp = out + f".tmp.{os.getpid()}"
    for p in (tmp, tmp + "-journal"):
        if os.path.exists(p):
            os.remove(p)

    typing_csv = os.path.join(meta, "typing.csv")
    pf_csv = os.path.join(meta, "plasmidfinder.csv")
    if not os.path.exists(typing_csv):
        sys.exit(f"missing {typing_csv}")

    con = sqlite3.connect(tmp)
    cur = con.cursor()
    cur.execute("""
        CREATE TABLE typing (
            acc TEXT PRIMARY KEY,
            rep_type TEXT,
            rep_type_accession TEXT,
            relaxase_type TEXT,
            relaxase_type_accession TEXT,
            mpf_type TEXT,
            mpf_type_accession TEXT,
            orit_type TEXT,
            orit_accession TEXT,
            predicted_mobility TEXT,
            pmlst_scheme TEXT,
            pmlst_st TEXT,
            pmlst_alleles TEXT,
            primary_cluster_id TEXT,
            secondary_cluster_id TEXT,
            host_range_rank TEXT,
            host_range_name TEXT,
            mash_nearest_neighbor TEXT,
            mash_neighbor_distance TEXT
        )
    """)
    n_typing = 0
    with open(typing_csv, newline="") as f:
        for r in csv.DictReader(f):
            acc = norm_acc(r.get("NUCCORE_ACC", ""))
            if not acc:
                continue
            cur.execute("""
                INSERT OR REPLACE INTO typing VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)
            """, (
                acc,
                (r.get("rep_type(s)") or "").strip(),
                (r.get("rep_type_accession(s)") or "").strip(),
                (r.get("relaxase_type(s)") or "").strip(),
                (r.get("relaxase_type_accession(s)") or "").strip(),
                (r.get("mpf_type") or "").strip(),
                (r.get("mpf_type_accession(s)") or "").strip(),
                (r.get("orit_type(s)") or "").strip(),
                (r.get("orit_accession(s)") or "").strip(),
                (r.get("predicted_mobility") or "").strip(),
                (r.get("PMLST_scheme") or "").strip(),
                (r.get("PMLST_sequence_type") or "").strip(),
                (r.get("PMLST_alleles") or "").strip(),
                (r.get("primary_cluster_id") or "").strip(),
                (r.get("secondary_cluster_id") or "").strip(),
                (r.get("predicted_host_range_overall_rank") or "").strip(),
                (r.get("predicted_host_range_overall_name") or "").strip(),
                (r.get("mash_nearest_neighbor") or "").strip(),
                (r.get("mash_neighbor_distance") or "").strip(),
            ))
            n_typing += 1

    cur.execute("CREATE TABLE plasmidfinder (acc TEXT PRIMARY KEY, typing TEXT)")
    pf = {}
    if os.path.exists(pf_csv):
        with open(pf_csv, newline="") as f:
            for r in csv.DictReader(f):
                acc = norm_acc(r.get("NUCCORE_ACC", ""))
                t = (r.get("typing") or "").strip()
                if acc and t:
                    pf.setdefault(acc, set()).add(t)
    for acc, vals in pf.items():
        cur.execute("INSERT OR REPLACE INTO plasmidfinder VALUES (?,?)",
                    (acc, ";".join(sorted(vals))))
    con.commit()
    con.execute("CREATE INDEX idx_pf_acc ON plasmidfinder(acc)")
    con.commit()
    con.close()
    os.replace(tmp, out)
    print(f"built {out}: typing={n_typing} plasmidfinder_acc={len(pf)}")


if __name__ == "__main__":
    main()
