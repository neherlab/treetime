#!/usr/bin/env bash
B=/home/richard/Projects/treetime/.out/bench-large
TT=$B/tools/treetime-drop
A=$B/ncov/subsets/5000.fasta
printf 'radius\tdrop\titer\trc\twall\trss_kb\tlnl\tplaces\trounds\n' > $B/sweep/results.tsv
run() {
  r=$1; d=$2; it=$3
  o=$B/sweep/r${r}_d${d}_i${it}; rm -rf $o; mkdir -p $o; cd $o
  timeout 3600 /usr/bin/time -v -o time.txt "$TT" optimize --build-tree \
    --tree-builder native-parsimony --no-indels --regraft-radius $r --regraft-slack 1 \
    --regraft-drop $d --max-iter $it --seed 1 -j 8 --verbosity debug \
    -a "$A" --output-tree-nwk tree.nwk > log.txt 2>&1
  rc=$?
  lnl=$(grep -oE "Iteration [0-9]+: likelihood [-0-9.e+]+" log.txt | tail -1 | awk '{print $NF}')
  pl=$(grep -o '[0-9]* places scored' log.txt | awk '{s+=$1}END{print s+0}')
  rd=$(grep -c "Regraft round" log.txt)
  w=$(grep "Elapsed (wall" time.txt | awk '{print $NF}')
  m=$(grep "Maximum resident" time.txt | awk '{print $NF}')
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $r $d $it $rc "$w" "$m" "${lnl:-NA}" "$pl" "$rd" >> $B/sweep/results.tsv
}
run 2 10 10
run 4 10 10
run 8 10 10
run 2 10 30
run 8 10 30
run 16 10 10
run 8 150 10
run 16 10 30
