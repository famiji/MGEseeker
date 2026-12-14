#!/bin/bash
# Single-genome MGE pipeline: prodigal/aragorn -> pVOG DIAMOND annotation ->
# GenBank -> pulse (plasmid) -> ICEfinder-opt -> PhiSpy (cached RF model) ->
# abricate+ISfinder -> IntegronFinder. Per-step exit code and wall time are
# recorded in timings.tsv; final counts in STATUS.json.
set -u
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$SCRIPT_DIR/config.sh"
GENOME=${1:?usage: mge_pipeline.sh <genome.fna.gz> <workdir>}
W=${2:?需要工作目录}
STATUS=$W/STATUS.json
TIME=$W/timings.tsv
rm -rf "$W"; mkdir -p "$W"; cd "$W"
: > "$TIME"
echo '{"done":false,"stage":"start"}' > "$STATUS"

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

gzip -dc "$GENOME" > genome.fna || { echo '{"done":true,"error":"unzip"}' > "$STATUS"; exit 1; }
echo '{"done":false,"stage":"annotate"}' > "$STATUS"

step prodigal 300 prodigal -i genome.fna -p single -g 11 -f gff -o anno.gff -a anno.faa -d anno.ffn -q
step aragorn  300 aragorn -o anno.tbl genome.fna
step pvog     120 bash -c "diamond blastp --query anno.faa --db \"$PVOG_DB\" --evalue 1e-5 --threads 1 --max-target-seqs 1 --quiet --outfmt 6 qseqid sseqid evalue bitscore > pvog_hits.tsv && python3 \"$SCRIPT_DIR/pvog_annot.py\" anno.faa pvog_hits.tsv pvog_products.tsv"
step gbk      300 python3 "$SCRIPT_DIR/fna2gbk.py" --fna genome.fna --gff anno.gff --trna anno.tbl --out genome.gbk --products pvog_products.tsv

echo '{"done":false,"stage":"pulse"}' > "$STATUS"
step pulse 900 bash -c "\"$PULSE_BIN\" -datadir \"$PULSE_DB\" -threads 1 genome.fna > pulse.tsv 2> pulse.err"

echo '{"done":false,"stage":"icefinder"}' > "$STATUS"
step ice 600 python3 -m icefinder_opt.cli assembly -i genome.fna -o ice_out -t 1

echo '{"done":false,"stage":"phispy"}' > "$STATUS"
step phispy 900 python3 "$SCRIPT_DIR/phispy_cached.py" --threads 2 --output_dir phispy_out genome.gbk

echo '{"done":false,"stage":"isfinder"}' > "$STATUS"
step isfinder 300 bash -c "abricate --db isfinder --minid 80 --mincov 80 --quiet genome.fna > isfinder.tsv 2> isfinder.err"

echo '{"done":false,"stage":"integron"}' > "$STATUS"
step integron 900 integron_finder --local-max --cpu 1 --outdir inf_out --prot-file anno.faa --annot-parser $SCRIPT_DIR/integron_annot_parser.py genome.fna

echo '{"done":false,"stage":"tn3"}' > "$STATUS"
step tn3 600 python3 "$TN3_TA_FINDER" -f genome.fna -o tn3_out -t 1

echo '{"done":false,"stage":"tncomp"}' > "$STATUS"
step tncomp 600 python3 "$TNCOMP_FINDER" -f genome.fna -o tncomp_out -p 1

# Tn-associated modules: reuse isfinder.tsv + a pre-computed AMRFinderPlus result
# ($MGE_AMR_DIR/<genome>.tsv; the pipeline does not run AMRFinderPlus itself).
AMR_DIR=${MGE_AMR_DIR:-$BASE/amrfinder_results}
AMR_TSV="$AMR_DIR/$(basename "$GENOME" .fna.gz).tsv"
if [ -f "$AMR_TSV" ]; then
  echo '{"done":false,"stage":"isarg"}' > "$STATUS"
  step isarg 300 python3 "$SCRIPT_DIR/is_associated_arg.py" --isfinder isfinder.tsv --amrfinder "$AMR_TSV" --distance 1000 -o isarg.tsv
  echo '{"done":false,"stage":"comptn"}' > "$STATUS"
  step comptn 300 python3 "$SCRIPT_DIR/composite_transposon.py" --isfinder isfinder.tsv --amrfinder "$AMR_TSV" -o comp_tn.tsv
fi

# 统计（区分"失败"与"0 检出"）
count() { [ -f "$1" ] && tail -n +2 "$1" 2>/dev/null | wc -l || echo 0; }
ICE_N=$( [ -f ice_out/ICE_details.tsv ] && tail -n +2 ice_out/ICE_details.tsv | wc -l || echo 0 )
ICE_OK=$(awk -F'\t' '$1=="ice"{print ($3==0?"1":"0")}' "$TIME")
PH_N=$( [ -f phispy_out/prophage_coordinates.tsv ] && wc -l < phispy_out/prophage_coordinates.tsv || echo 0 )
PH_OK=$(awk -F'\t' '$1=="phispy"{print ($3==0?"1":"0")}' "$TIME")
IS_N=$( [ -f isfinder.tsv ] && tail -n +2 isfinder.tsv | wc -l || echo 0)
IS_OK=$(awk -F'\t' '$1=="isfinder"{print ($3==0?"1":"0")}' "$TIME")
IN_N=$(grep -hv "^#" inf_out/*/*.integrons 2>/dev/null | wc -l)
IN_OK=$(awk -F'\t' '$1=="integron"{print ($3==0?"1":"0")}' "$TIME")

PL_N=$( [ -f pulse.tsv ] && tail -n +2 pulse.tsv | wc -l || echo 0 )
PL_OK=$(awk -F'\t' '$1=="pulse"{print ($3==0?"1":"0")}' "$TIME")

TN3_N=$( [ -f tn3_out/genome.txt ] && awk '/^\*Candidate/{n++} END{print n+0}' tn3_out/genome.txt || echo 0 )
TN3_OK=$(awk -F'\t' '$1=="tn3"{print ($3==0?"1":"0")}' "$TIME")
TNC_N=$( [ -f tncomp_out/genome_composite.txt ] && awk '/^\*Candidate/{n++} END{print n+0}' tncomp_out/genome_composite.txt || echo 0 )
TNC_OK=$(awk -F'\t' '$1=="tncomp"{print ($3==0?"1":"0")}' "$TIME")

if [ -f "$AMR_TSV" ]; then
  ISARG_N=$( [ -f isarg.tsv ] && tail -n +2 isarg.tsv | wc -l || echo 0 )
  ISARG_OK=$(awk -F'\t' '$1=="isarg"{print ($3==0?"1":"0")}' "$TIME")
  COMP_N=$( [ -f comp_tn.tsv ] && tail -n +2 comp_tn.tsv | wc -l || echo 0 )
  COMP_ARG_N=$( [ -f comp_tn.tsv ] && awk -F'\t' 'NR>1 && $13>0' comp_tn.tsv | wc -l || echo 0 )
  COMP_OK=$(awk -F'\t' '$1=="comptn"{print ($3==0?"1":"0")}' "$TIME")
else
  ISARG_N="" ISARG_OK="" COMP_N="" COMP_ARG_N="" COMP_OK=""
fi

python3 - "$STATUS" "$ICE_N" "$ICE_OK" "$PH_N" "$PH_OK" "$IS_N" "$IS_OK" "$IN_N" "$IN_OK" "$PL_N" "$PL_OK" "$TN3_N" "$TN3_OK" "$TNC_N" "$TNC_OK" "$ISARG_N" "$ISARG_OK" "$COMP_N" "$COMP_ARG_N" "$COMP_OK" <<'PY'
import json, sys
st, ice, iceok, ph, phok, is_, isok, ig, igok, pl, plok, t3, t3ok, tc, tcok, ia, iaok, cn, ca, cnok = sys.argv[1:]
def val(n, ok):
    if not n:
        return "NA"
    return int(n) if ok == "1" else "FAILED"
json.dump({"done": True,
           "ICE": val(ice, iceok), "phage": val(ph, phok),
           "IS": val(is_, isok), "integron": val(ig, igok),
           "plasmid": val(pl, plok),
           "tn3": val(t3, t3ok), "tncomp": val(tc, tcok),
           "is_arg": val(ia, iaok), "comp_tn": val(cn, cnok),
           "comp_tn_arg": val(ca, cnok) if ca else "NA"},
          open(st, "w"))
PY
