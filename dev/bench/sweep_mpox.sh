#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
scripts=$(realpath "$(dirname "${BASH_SOURCE[0]}")")
B=$(realpath -m "$scripts/../../.out/bench-large")
TT=$B/tools/treetime-drop
A=$B/mpox/subsets/2000.fasta
mkdir -p "$B/sweep"
(
  set -C
  printf 'radius\titer\trc\twall\trss_kb\tlnl\tplaces\trounds\n' >"$B/sweep/mpox.tsv"
)
for cfg in "8 10" "8 30" "16 30"; do
  read -r r it <<<"$cfg"
  o=$B/sweep/mpox_r${r}_i${it}
  mkdir "$o"
  cd "$o"
  rc=0
  timeout 3600 /usr/bin/time -v -o time.txt "$TT" optimize --build-tree \
    --tree-builder native-parsimony --no-indels --regraft-radius "$r" --regraft-slack 1 \
    --max-iter "$it" --seed 1 -j 8 --verbosity debug -a "$A" --output-tree-nwk tree.nwk >log.txt 2>&1 || rc=$?
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$r" "$it" "$rc" \
    "$(grep 'Elapsed (wall' time.txt | awk '{print $NF}')" \
    "$(grep 'Maximum resident' time.txt | awk '{print $NF}')" \
    "$(awk 'match($0, /Iteration [0-9]+: likelihood [-0-9.e+]+/) {v=substr($0,RSTART,RLENGTH)} END {sub(/^.*likelihood /,"",v); print v}' log.txt)" \
    "$(awk 'match($0, /[0-9]+ places scored/) {s+=substr($0, RSTART, RLENGTH)} END {print s+0}' log.txt)" \
    "$(awk '/Regraft round:/ {n++} END {print n+0}' log.txt)" >>"$B/sweep/mpox.tsv"
done
