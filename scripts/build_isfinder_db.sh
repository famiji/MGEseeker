#!/bin/bash
# Build the abricate `isfinder` database (IS-only entries) from famiji/ISfinder-database.
# Usage: scripts/build_isfinder_db.sh [workdir]
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
source "$REPO/scripts/config.sh"
WORK=${1:-$(mktemp -d)}
cd "$WORK"
curl -sL -o isf.tar.gz https://codeload.github.com/famiji/ISfinder-database/tar.gz/refs/heads/main
tar xzf isf.tar.gz
SRC=$(ls -d ISfinder-database-*/data | head -1)
DB=$M/envs/amr/db/isfinder
mkdir -p "$DB"
python3 - "$SRC" "$DB" <<'PY'
import sys, csv
src, db = sys.argv[1], sys.argv[2]
meta = {}
with open(f"{src}/ISfinder_database.tsv") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        meta[row["name"]] = row
kept = total = 0
with open(f"{src}/ISfinder_sequences.fasta") as fi, open(f"{db}/sequences", "w") as fo:
    keep = False
    for line in fi:
        if line.startswith(">"):
            name = line[1:].strip().split()[0]
            row = meta.get(name, {})
            keep = row.get("mge_type", "") == "IS"
            total += 1
            if keep:
                kept += 1
                acc = row.get("accession") or "-"
                fam = row.get("family") or "-"
                fo.write(f">isfinder~~~{name}~~~{acc}~~~{fam} IS\n")
        elif keep:
            fo.write(line)
print(f"ISfinder: kept {kept}/{total} IS-only entries")
PY
rm -f "$DB"/sequences.n* "$DB"/sequences.p* "$DB"/sequences.t* 2>/dev/null || true
abricate --setupdb >/dev/null
abricate --list | grep -i isfinder
