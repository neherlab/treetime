#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
scripts=$(realpath "$(dirname "${BASH_SOURCE[0]}")")
B=$(realpath -m "$scripts/../../.out/bench-large")
TT=$B/tools/treetime-drop
IQ=iqtree3
mkdir -p "$B/sweep"
(
  set -C
  printf 'n\tarm\trc\twall\trss_kb\tlnl_run\tplaces\trounds\n' >"$B/sweep/lassa.tsv"
)
for n in 50 200 500; do
  A=$B/lassa/subsets/$n.fasta
  for arm in build r2i10 r8i30 r16i30 r8i30ns cmaple iqtree; do
    o=$B/sweep/lassa_${n}_${arm}
    mkdir "$o"
    cd "$o"
    case "$arm" in
    build) cmd=("$TT" optimize --build-tree --tree-builder native-parsimony --no-indels --max-iter 0 --seed 1 -j 8 --verbosity debug -a "$A" --output-tree-nwk tree.nwk) ;;
    r2i10) cmd=("$TT" optimize --build-tree --tree-builder native-parsimony --no-indels --regraft-radius 2 --regraft-slack 1 --max-iter 10 --seed 1 -j 8 --verbosity debug -a "$A" --output-tree-nwk tree.nwk) ;;
    r8i30) cmd=("$TT" optimize --build-tree --tree-builder native-parsimony --no-indels --regraft-radius 8 --regraft-slack 1 --max-iter 30 --seed 1 -j 8 --verbosity debug -a "$A" --output-tree-nwk tree.nwk) ;;
    r16i30) cmd=("$TT" optimize --build-tree --tree-builder native-parsimony --no-indels --regraft-radius 16 --regraft-slack 1 --max-iter 30 --seed 1 -j 8 --verbosity debug -a "$A" --output-tree-nwk tree.nwk) ;;
    r8i30ns) cmd=("$TT" optimize --build-tree --tree-builder native-parsimony --no-indels --regraft-radius 8 --max-iter 30 --seed 1 -j 8 --verbosity debug -a "$A" --output-tree-nwk tree.nwk) ;;
    cmaple) cmd=("$B/tools/cmaple32/build/cmaple" -aln "$A" -nt 8 --seed 1 --prefix cm --overwrite) ;;
    iqtree) cmd=("$IQ" -s "$A" --fast -m GTR -T 8 --seed 1 --prefix iq -redo) ;;
    esac
    rc=0
    timeout 3600 /usr/bin/time -v -o time.txt "${cmd[@]}" >log.txt 2>&1 || rc=$?
    case "$arm" in cmaple) [ -f cm.treefile ] && cp cm.treefile tree.nwk ;; iqtree) [ -f iq.treefile ] && cp iq.treefile tree.nwk ;; esac
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$n" "$arm" "$rc" \
      "$(grep 'Elapsed (wall' time.txt | awk '{print $NF}')" \
      "$(grep 'Maximum resident' time.txt | awk '{print $NF}')" \
      "$(awk 'match($0, /Iteration [0-9]+: likelihood [-0-9.e+]+/) {v=substr($0,RSTART,RLENGTH)} END {sub(/^.*likelihood /,"",v); print v}' log.txt)" \
      "$(awk 'match($0, /[0-9]+ places scored/) {s+=substr($0, RSTART, RLENGTH)} END {print s+0}' log.txt)" \
      "$(awk '/Regraft round:/ {n++} END {print n+0}' log.txt)" >>"$B/sweep/lassa.tsv"
  done
done
