#!/usr/bin/env bash
# Usage: speed_arm.sh <binary-tag> <dataset> <N> <radius> <max-iter> [extra optimize args...]
# One timed regraft run of tools/treetime-<binary-tag> on <dataset>/subsets/<N>.fasta,
# scored like score_one.sh (Fitch parsimony, and `optimize --max-iter 1 --no-indels`
# with the reference binary, so arms built by different binaries compare).
# Writes speed/<tag>_<dataset>_<N>_r<radius>_i<iter><suffix>/ and appends to speed/results.tsv.
# SUFFIX names arms that differ only in the extra arguments.
set -uo pipefail
B=/home/richard/Projects/treetime/.out/bench-large
tag=$1 ds=$2 n=$3 r=$4 it=$5
shift 5
TT=$B/tools/treetime-$tag
REF=$B/tools/treetime-2da9d25ce
P=/home/richard/.local/share/mise/installs/pixi/0.81.0/pixi
aln=$B/$ds/subsets/$n.fasta
name=${tag}_${ds//\//-}_${n}_r${r}_i${it}${SUFFIX:-}
o=$B/speed/$name
rm -rf "$o" && mkdir -p "$o" && cd "$o" || exit 1
[ -f $B/speed/results.tsv ] ||
  printf 'arm\trc\twall\trss_kb\tregraft_rounds\twalked\tplaces\tlog_lnl\tparsimony\tscore_lnl\n' > $B/speed/results.tsv

timeout "${TIMEOUT:-3600}" /usr/bin/time -v -o time.txt "$TT" optimize --build-tree \
  --tree-builder native-parsimony --no-indels --regraft-radius "$r" --max-iter "$it" \
  --seed 1 -j 8 --verbosity debug -a "$aln" --output-tree-nwk tree.nwk "$@" > log.txt 2>&1
rc=$?

wall=$(grep 'Elapsed (wall' time.txt | awk '{print $NF}')
rss=$(grep 'Maximum resident' time.txt | awk '{print $NF}')
rounds=$(grep -c 'Regraft round:' log.txt)
walked=$(grep -oE '[0-9]+ subtrees walked' log.txt | awk '{s+=$1}END{print s+0}')
places=$(grep -oE '[0-9]+ places scored' log.txt | awk '{s+=$1}END{print s+0}')
lnl=$(grep -oE 'Iteration [0-9]+: likelihood [-0-9.e+]+' log.txt | tail -1 | awk '{print $NF}')
pars=NA score=NA
if [ -s tree.nwk ]; then
  pars=$($P run --manifest-path $B/tools/env/pixi.toml python -I $B/scripts/fitch.py tree.nwk "$aln" | awk '{print $1}')
  mkdir -p score && (cd score && "$REF" optimize -a "$aln" -t ../tree.nwk --no-indels --max-iter 1 \
    -j 8 --verbosity debug -O . > log.txt 2>&1)
  score=$(grep -oE 'Iteration [0-9]+: likelihood [-0-9.e+]+' score/log.txt | tail -1 | awk '{print $NF}')
fi
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" $rc "$wall" "$rss" "$rounds" "$walked" "$places" \
  "${lnl:-NA}" "$pars" "${score:-NA}" | tee -a $B/speed/results.tsv
