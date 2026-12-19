#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
scripts=$(realpath "$(dirname "${BASH_SOURCE[0]}")")
B=$(realpath -m "$scripts/../../.out/bench-large")
TT=$B/tools/treetime-drop
A=$B/ncov/subsets/5000.fasta
mkdir -p "$B/sweep"
(
  set -C
  printf 'radius\tdrop\titer\trc\twall\trss_kb\tlnl\tplaces\trounds\n' >"$B/sweep/results.tsv"
)
run() {
  r=$1
  d=$2
  it=$3
  o=$B/sweep/r${r}_d${d}_i${it}
  mkdir "$o"
  cd "$o"
  rc=0
  timeout 3600 /usr/bin/time -v -o time.txt "$TT" optimize --build-tree \
    --tree-builder native-parsimony --no-indels --regraft-radius "$r" --regraft-slack 1 \
    --regraft-drop "$d" --max-iter "$it" --seed 1 -j 8 --verbosity debug \
    -a "$A" --output-tree-nwk tree.nwk >log.txt 2>&1 || rc=$?
  lnl=$(awk 'match($0, /Iteration [0-9]+: likelihood [-0-9.e+]+/) {v=substr($0,RSTART,RLENGTH)} END {sub(/^.*likelihood /,"",v); print v}' log.txt)
  pl=$(awk 'match($0, /[0-9]+ places scored/) {s+=substr($0, RSTART, RLENGTH)} END {print s+0}' log.txt)
  rd=$(awk '/Regraft round:/ {n++} END {print n+0}' log.txt)
  w=$(grep "Elapsed (wall" time.txt | awk '{print $NF}')
  m=$(grep "Maximum resident" time.txt | awk '{print $NF}')
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$r" "$d" "$it" "$rc" "$w" "$m" "${lnl:-NA}" "$pl" "$rd" >>"$B/sweep/results.tsv"
}
run 2 10 10
run 4 10 10
run 8 10 10
run 2 10 30
run 8 10 30
run 16 10 10
run 8 150 10
run 16 10 30
