#!/usr/bin/env bash
B=/home/richard/Projects/treetime/.out/bench-large
TT=$B/tools/treetime-drop
A=$B/mpox/subsets/2000.fasta
printf 'radius\titer\trc\twall\trss_kb\tlnl\tplaces\trounds\n' > $B/sweep/mpox.tsv
for cfg in "8 10" "8 30" "16 30"; do
  set -- $cfg; r=$1; it=$2
  o=$B/sweep/mpox_r${r}_i${it}; rm -rf $o; mkdir -p $o; cd $o
  timeout 3600 /usr/bin/time -v -o time.txt "$TT" optimize --build-tree \
    --tree-builder native-parsimony --no-indels --regraft-radius $r --regraft-slack 1 \
    --max-iter $it --seed 1 -j 8 --verbosity debug -a "$A" --output-tree-nwk tree.nwk > log.txt 2>&1
  rc=$?
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $r $it $rc \
    "$(grep 'Elapsed (wall' time.txt|awk '{print $NF}')" \
    "$(grep 'Maximum resident' time.txt|awk '{print $NF}')" \
    "$(grep -oE 'Iteration [0-9]+: likelihood [-0-9.e+]+' log.txt|tail -1|awk '{print $NF}')" \
    "$(grep -o '[0-9]* places scored' log.txt|awk '{s+=$1}END{print s+0}')" \
    "$(grep -c 'Regraft round' log.txt)" >> $B/sweep/mpox.tsv
done
