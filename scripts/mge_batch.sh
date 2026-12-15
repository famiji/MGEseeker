#!/bin/bash
# Batch runner: takes a list of genome .fna.gz paths and a work dir, runs
# mge_pipeline.sh with rush concurrency, writes summary.tsv and timings_all.tsv.
set -u
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$SCRIPT_DIR/config.sh"
LIST=${1:?usage: mge_batch.sh <list.txt> <outdir> [jobs]}
OUT=${2:?outdir required}
J=${3:-2}
if [ ! -f "$LIST" ]; then
  echo "genome list not found: $LIST" >&2
  exit 1
fi
case $J in ''|0|*[!0-9]*)
  echo "jobs must be a positive integer: $J" >&2
  exit 2
  ;;
esac

# Basenames define workdirs; collisions would make concurrent jobs delete or
# overwrite each other's results.
awk -F/ '
  $0 == "" { next }
  {
    name = $NF
    sub(/\.fna\.gz$/, "", name)
    if (name == "" || name == "." || name == "..") {
      printf "invalid genome name on list line %d\n", NR > "/dev/stderr"
      bad = 1
    } else if (seen[name]++) {
      printf "duplicate genome name: %s\n", name > "/dev/stderr"
      bad = 1
    }
  }
  END { exit bad }
' "$LIST" || exit 1

mkdir -p "$OUT" || exit 1
OUT=$(cd "$OUT" && pwd) || exit 1
rm -f "$OUT/BATCH_DONE" || exit 1

run_one() {
  # resumable: skip genomes whose previous run finished cleanly
  if [ -f "$2/STATUS.json" ] && grep -q '"done": true' "$2/STATUS.json" &&
     ! grep -q 'FAILED' "$2/STATUS.json" && ! grep -q '"error"' "$2/STATUS.json"; then
    return 0
  fi
  if ! "$SCRIPT_DIR/mge_pipeline.sh" "$1" "$2" >/dev/null 2>&1; then
    echo "pipeline failed: $1 (workdir: $2)" >&2
    return 1
  fi
}
export -f run_one
export SCRIPT_DIR

rush_status=0
rush -j "$J" "g=\"{}\"; n=\$(basename \"\$g\" .fna.gz); run_one \"\$g\" \"$OUT/\$n\"" < "$LIST" >/dev/null || rush_status=$?

# 汇总检出 + 耗时（单进程 python，避免 8 万次启动开销）
python3 - "$OUT" <<'PY'
import glob, json, os, sys
out = sys.argv[1]
summary = os.path.join(out, "summary.tsv")
summary_tmp = f"{summary}.tmp.{os.getpid()}"
with open(summary_tmp, "w") as fh:
    fh.write("genome\tICE\tphage\tIS\tintegron\tplasmid\tTn3\tcomp_Tn\n")
    for s in sorted(glob.glob(os.path.join(out, "*", "STATUS.json"))):
        g = os.path.basename(os.path.dirname(s))
        try:
            with open(s) as sf:
                d = json.load(sf)
        except Exception:
            continue
        fh.write("\t".join(str(x) for x in [g, d.get("ICE"), d.get("phage"), d.get("IS"), d.get("integron"), d.get("plasmid"), d.get("Tn3"), d.get("comp_Tn")]) + "\n")
os.replace(summary_tmp, summary)

timings = os.path.join(out, "timings_all.tsv")
timings_tmp = f"{timings}.tmp.{os.getpid()}"
with open(timings_tmp, "w") as fo:
    for t in sorted(glob.glob(os.path.join(out, "*", "timings.tsv"))):
        g = os.path.basename(os.path.dirname(t))
        with open(t) as ti:
            for line in ti:
                if line.strip():
                    fo.write(g + "\t" + line)
os.replace(timings_tmp, timings)
PY
summary_status=$?

if [ "$rush_status" -eq 0 ] && [ "$summary_status" -eq 0 ]; then
  touch "$OUT/BATCH_DONE" || exit 1
else
  echo "batch failed; BATCH_DONE was not written" >&2
  exit 1
fi
