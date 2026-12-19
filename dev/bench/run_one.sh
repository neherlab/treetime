#!/usr/bin/env bash
# Usage: run_one.sh <dataset> <N> <tool> <seed>
# tools: tt_build | tt_spr | iqtree | cmaple | cmaple16
# Writes runs/<dataset>/<N>/<tool>_s<seed>/{tree.nwk,time.txt,log.txt,status}
set -uo pipefail
B=/home/richard/Projects/treetime/.out/bench-large
ds=$1 n=$2 tool=$3 seed=$4
aln=$B/$ds/subsets/$n.fasta
out=$B/runs/$ds/$n/${tool}_s$seed
TT=$B/tools/treetime-2da9d25ce
TIMEOUT=${TIMEOUT:-3600}
rm -rf "$out" && mkdir -p "$out" && cd "$out" || exit 1

case $tool in
  tt_build)
    cmd=("$TT" optimize --build-tree --tree-builder native-parsimony --no-indels
         --max-iter 0 --seed "$seed" -j 8 --verbosity debug
         -a "$aln" --output-tree-nwk tree.nwk) ;;
  tt_spr)
    cmd=("$TT" optimize --build-tree --tree-builder native-parsimony --no-indels
         --regraft-radius 2 --regraft-slack 1 --seed "$seed" -j 8 --verbosity debug
         -a "$aln" --output-inferred-tree-nwk built.nwk --output-tree-nwk tree.nwk) ;;
  iqtree)
    cmd=(/home/richard/.local/share/mise/installs/github-iqtree-iqtree3/3.1.4/bin/iqtree3 -s "$aln" --fast -m GTR -T 8 --seed "$seed" --prefix iq -redo) ;;
  cmaple)
    cmd=("$B/tools/cmaple32/build/cmaple" -aln "$aln" -nt 8 --seed "$seed" --prefix cm --overwrite) ;;
  cmaple16)
    cmd=("$B/tools/cmaple/build/cmaple" -aln "$aln" -nt 8 --seed "$seed" --prefix cm --overwrite) ;;
  *) echo "unknown tool $tool" >&2; exit 2 ;;
esac

printf '%q ' "${cmd[@]}" > cmd.txt
timeout "$TIMEOUT" /usr/bin/time -v -o time.txt "${cmd[@]}" > log.txt 2>&1
rc=$?
echo "$rc" > status
case $tool in
  iqtree) [ -f iq.treefile ] && cp iq.treefile tree.nwk ;;
  cmaple*) [ -f cm.treefile ] && cp cm.treefile tree.nwk ;;
esac
wall=$(grep "Elapsed (wall" time.txt 2>/dev/null | awk '{print $NF}')
rss=$(grep "Maximum resident" time.txt 2>/dev/null | awk '{print $NF}')
echo -e "$ds\t$n\t$tool\t$seed\t$rc\t$wall\t$rss" | tee -a $B/runs/summary.tsv
