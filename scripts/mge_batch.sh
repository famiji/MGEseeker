#!/bin/bash
# Batch runner: takes a list of genome .fna.gz paths and a work dir, runs
# mge_pipeline.sh with rush concurrency, writes summary.tsv and timings_all.tsv.
set -u
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$SCRIPT_DIR/config.sh"
LIST=${1:?usage: mge_batch.sh <list.txt> <outdir> [jobs]}
OUT=${2:?outdir required}
J=${3:-2}
mkdir -p "$OUT"
rm -f "$OUT/BATCH_DONE"

run_one() {
  "$SCRIPT_DIR/mge_pipeline.sh" "$1" "$2" >/dev/null 2>&1
}
export -f run_one
export SCRIPT_DIR

cat "$LIST" | rush -j "$J" "g={}; n=\$(basename \$g .fna.gz); run_one \"\$g\" \"$OUT/\$n\"" >/dev/null 2>&1

# 汇总检出
printf "genome\tICE\tphage\tIS\tintegron\tplasmid\ttn3\ttncomp\tis_arg\tcomp_tn\tcomp_tn_arg\n" > "$OUT/summary.tsv"
for s in "$OUT"/*/STATUS.json; do
  [ -f "$s" ] || continue
  python3 - "$s" "$(basename "$(dirname "$s")")" >> "$OUT/summary.tsv" <<'PY'
import json, sys
d = json.load(open(sys.argv[1]))
print("\t".join(str(x) for x in [sys.argv[2], d.get("ICE"), d.get("phage"), d.get("IS"), d.get("integron"), d.get("plasmid"), d.get("tn3"), d.get("tncomp"), d.get("is_arg"), d.get("comp_tn"), d.get("comp_tn_arg")]))
PY
done

# 汇总耗时（只统计成功的）
: > "$OUT/timings_all.tsv"
for t in "$OUT"/*/timings.tsv; do
  [ -f "$t" ] || continue
  awk -F'\t' -v g="$(basename "$(dirname "$t")")" '{print g"\t"$0}' "$t" >> "$OUT/timings_all.tsv"
done
touch "$OUT/BATCH_DONE"
