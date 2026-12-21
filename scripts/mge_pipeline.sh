#!/bin/bash
# Single-genome MGE pipeline: prodigal/aragorn -> pVOG DIAMOND annotation ->
# GenBank -> pulse (plasmid) -> ICEfinder-opt -> PhiSpy (cached RF model) ->
# abricate+ISfinder -> IntegronFinder. Per-step exit code and wall time are
# recorded in timings.tsv; final counts in STATUS.json.
set -u
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$SCRIPT_DIR/config.sh"
GENOME=${1:?usage: mge_pipeline.sh <genome.fna.gz> <workdir>}
W=${2:?workdir required}

# The input is opened after cd "$W"; make both paths absolute before changing
# directory so relative paths are resolved against the caller's cwd.
if [ ! -f "$GENOME" ]; then
  echo "genome not found: $GENOME" >&2
  exit 1
fi
case $GENOME in /*) ;; *) GENOME=$PWD/$GENOME ;; esac
case $W in /*) ;; *) W=$PWD/$W ;; esac
if [ "$W" = / ]; then
  echo "workdir must not be /" >&2
  exit 1
fi

STATUS=$W/STATUS.json
TIME=$W/timings.tsv
rm -rf -- "$W" || exit 1
mkdir -p -- "$W" || exit 1
cd "$W" || exit 1
: > "$TIME" || exit 1

write_status() {
  local tmp=$STATUS.tmp.$$
  printf '%s\n' "$1" > "$tmp" && mv -f "$tmp" "$STATUS"
}
write_status '{"done":false,"stage":"start"}'

step() {  # step <名称> <超时秒> <命令...>
  local name=$1 to=$2; shift 2
  local s=$(date +%s.%N)
  timeout "$to" "$@" > "$name.log" 2>&1
  local code=$?
  local e=$(date +%s.%N)
  local sec
  sec=$(awk -v a="$s" -v b="$e" 'BEGIN{printf "%.1f", b-a}')
  printf '%s\t%.1f\t%d\n' "$name" "$sec" "$code" >> "$TIME"
  return $code
}

gzip -dc "$GENOME" > genome.fna || { write_status '{"done":true,"error":"unzip"}'; exit 1; }
write_status '{"done":false,"stage":"annotate"}'

step prodigal 300 prodigal -i genome.fna -p single -g 11 -f gff -o anno.gff -a anno.faa -d anno.ffn -q
step aragorn  300 aragorn -o anno.tbl genome.fna
step pvog     120 bash -c "diamond blastp --query anno.faa --db \"$PVOG_DB\" --evalue 1e-5 --threads 1 --max-target-seqs 1 --quiet --outfmt 6 qseqid sseqid evalue bitscore > pvog_hits.tsv && python3 \"$SCRIPT_DIR/pvog_annot.py\" anno.faa pvog_hits.tsv pvog_products.tsv"
step gbk      300 python3 "$SCRIPT_DIR/fna2gbk.py" --fna genome.fna --gff anno.gff --trna anno.tbl --out genome.gbk --products pvog_products.tsv

write_status '{"done":false,"stage":"pulse"}'
step pulse 900 bash -c "\"$PULSE_BIN\" -datadir \"$PULSE_DB\" -threads 1 genome.fna > pulse.tsv 2> pulse.err"
write_status '{"done":false,"stage":"plasmid_typing"}'
step plasmid_typing 60 python3 "$SCRIPT_DIR/annotate_pulse_plsdb.py" --pulse pulse.tsv --out plasmid_typing.tsv --db "$PLSDB_TYPING_DB"

write_status '{"done":false,"stage":"icefinder"}'
step ice 600 python3 -m icefinder_opt.cli assembly -i genome.fna -o ice_out -t 1

write_status '{"done":false,"stage":"phispy"}'
step phispy 900 python3 "$SCRIPT_DIR/phispy_cached.py" --threads 2 --output_dir phispy_out genome.gbk

write_status '{"done":false,"stage":"isfinder"}'
step isfinder 300 bash -c "abricate --db isfinder --minid 80 --mincov 80 --quiet genome.fna > isfinder.tsv 2> isfinder.err"

write_status '{"done":false,"stage":"integron"}'
step integron 900 integron_finder --local-max --promoter-attI --cpu 1 --outdir inf_out --prot-file anno.faa --annot-parser "$SCRIPT_DIR/integron_annot_parser.py" genome.fna

write_status '{"done":false,"stage":"tn3"}'
step tn3 600 python3 "$TN3_TA_FINDER" -f genome.fna -o tn3_out -t 1


write_status '{"done":false,"stage":"comptn"}'
step comptn 300 python3 "$SCRIPT_DIR/composite_transposon.py" --isfinder isfinder.tsv --genome "$(basename "$GENOME" .fna.gz)" -o comp_tn.tsv

# 统计（区分"失败"与"0 检出"）
count() { [ -f "$1" ] && tail -n +2 "$1" 2>/dev/null | wc -l || echo 0; }
ICE_N=$( [ -f ice_out/ICE_details.tsv ] && tail -n +2 ice_out/ICE_details.tsv | wc -l || echo 0 )
ICE_OK=$(awk -F'\t' '$1=="ice"{print ($3==0?"1":"0")}' "$TIME")
PH_N=$( [ -f phispy_out/prophage_coordinates.tsv ] && wc -l < phispy_out/prophage_coordinates.tsv || echo 0 )
PH_OK=$(awk -F'\t' '$1=="phispy"{print ($3==0?"1":"0")}' "$TIME")
IS_N=$( [ -f isfinder.tsv ] && tail -n +2 isfinder.tsv | wc -l || echo 0)
IS_OK=$(awk -F'\t' '$1=="isfinder"{print ($3==0?"1":"0")}' "$TIME")
IN_N=$(find inf_out -type f -name '*.integrons' -exec cat {} + 2>/dev/null | awk -F'\t' '!/^#/ && $1!="ID_integron" && $1!="" && !seen[$1]++ {n++} END {print n+0}')
IN_OK=$(awk -F'\t' '$1=="integron"{print ($3==0?"1":"0")}' "$TIME")

PL_N=$( [ -f pulse.tsv ] && tail -n +2 pulse.tsv | wc -l || echo 0 )
PL_OK=$(awk -F'\t' '$1=="pulse"{print ($3==0?"1":"0")}' "$TIME")

TN3_N=$( [ -f tn3_out/genome.txt ] && awk '/^\*Candidate/{n++} END{print n+0}' tn3_out/genome.txt || echo 0 )
TN3_OK=$(awk -F'\t' '$1=="tn3"{print ($3==0?"1":"0")}' "$TIME")
COMP_N=$( [ -f comp_tn.tsv ] && tail -n +2 comp_tn.tsv | wc -l || echo 0 )
COMP_OK=$(awk -F'\t' '$1=="comptn"{print ($3==0?"1":"0")}' "$TIME")

python3 - "$STATUS" "$ICE_N" "$ICE_OK" "$PH_N" "$PH_OK" "$IS_N" "$IS_OK" "$IN_N" "$IN_OK" "$PL_N" "$PL_OK" "$TN3_N" "$TN3_OK" "$COMP_N" "$COMP_OK" <<'PY' || exit 1
import json, os, sys
st, ice, iceok, ph, phok, is_, isok, ig, igok, pl, plok, t3, t3ok, cn, cnok = sys.argv[1:]
def val(n, ok):
    if not n:
        return "NA"
    return int(n) if ok == "1" else "FAILED"
tmp = f"{st}.tmp.{os.getpid()}"
with open(tmp, "w") as fh:
    json.dump({"done": True,
               "ICE": val(ice, iceok), "phage": val(ph, phok),
               "IS": val(is_, isok), "integron": val(ig, igok),
               "plasmid": val(pl, plok),
               "Tn3": val(t3, t3ok), "comp_Tn": val(cn, cnok)}, fh)
os.replace(tmp, st)
PY

# 清理大体积中间文件；保留分类/坐标结果（isfinder.tsv, comp_tn.tsv, ice_out/ICE_*.tsv,
# phispy_out/prophage_coordinates.tsv, inf_out/.../*.integrons|summary, pulse.tsv, plasmid_typing.tsv, tn3_out/genome.txt）
rm -rf genome.fna anno.gff anno.faa anno.ffn anno.tbl genome.gbk phispy_out/genome.gbk tn3_out/tblastn tn3_out/tmp
