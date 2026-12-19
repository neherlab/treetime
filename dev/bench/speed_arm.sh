#!/usr/bin/env bash
# Usage: speed_arm.sh <binary-tag> <dataset> <N> <radius> <max-iter> [extra optimize args...]
# One timed regraft run of tools/treetime-<binary-tag> on <dataset>/subsets/<N>.fasta,
# scored with Fitch parsimony and `optimize --max-iter 1 --no-indels`
# with the reference binary, so arms built by different binaries compare.
# Writes speed/<tag>_<dataset>_<N>_r<radius>_i<iter><suffix>/ and appends to speed/results.tsv.
# SUFFIX names arms that differ only in the extra arguments.
set -euo pipefail
export LC_ALL=C
scripts=$(realpath "$(dirname "${BASH_SOURCE[0]}")")
B=$(realpath -m "$scripts/../../.out/bench-large")
tag=$1 ds=$2 n=$3 r=$4 it=$5
shift 5
TT=$B/tools/treetime-$tag
REF=$B/tools/treetime-2da9d25ce
aln=$B/$ds/subsets/$n.fasta
name=${tag}_${ds//\//-}_${n}_r${r}_i${it}${SUFFIX:-}
o=$B/speed/$name
if [[ $name == */* || $ds == /* || /$ds/ == */../* ]]; then
  printf 'Invalid benchmark path: %s\n' "$name" >&2
  exit 2
fi
mkdir -p "$B/speed"
mkdir "$o"
cd "$o"
[ -f "$B/speed/results.tsv" ] ||
  printf 'arm\trc\twall\trss_kb\tregraft_rounds\twalked\tplaces\tlog_lnl\tparsimony\tscore_lnl\n' >"$B/speed/results.tsv"

rc=0
timeout "${TIMEOUT:-3600}" /usr/bin/time -v -o time.txt "$TT" optimize --build-tree \
  --tree-builder native-parsimony --no-indels --regraft-radius "$r" --max-iter "$it" \
  --seed 1 -j 8 --verbosity debug -a "$aln" --output-tree-nwk tree.nwk "$@" >log.txt 2>&1 || rc=$?

wall=$(grep 'Elapsed (wall' time.txt | awk '{print $NF}')
rss=$(grep 'Maximum resident' time.txt | awk '{print $NF}')
rounds=$(awk '/Regraft round:/ {n++} END {print n+0}' log.txt)
walked=$(awk 'match($0, /[0-9]+ subtrees walked/) {s+=substr($0, RSTART, RLENGTH)} END {print s+0}' log.txt)
places=$(awk 'match($0, /[0-9]+ places scored/) {s+=substr($0, RSTART, RLENGTH)} END {print s+0}' log.txt)
lnl=$(awk 'match($0, /Iteration [0-9]+: likelihood [-0-9.e+]+/) {v=substr($0,RSTART,RLENGTH)} END {sub(/^.*likelihood /,"",v); print v}' log.txt)
pars=NA score=NA
if [ -s tree.nwk ]; then
  pars=$(pixi run --manifest-path "$B/tools/env/pixi.toml" python -I "$scripts/fitch.py" tree.nwk "$aln" | awk '{print $1}')
  mkdir score
  (cd score && "$REF" optimize -a "$aln" -t ../tree.nwk --no-indels --max-iter 1 \
    -j 8 --verbosity debug -O . >log.txt 2>&1)
  score=$(awk 'match($0, /Iteration [0-9]+: likelihood [-0-9.e+]+/) {v=substr($0,RSTART,RLENGTH)} END {sub(/^.*likelihood /,"",v); print v}' score/log.txt)
fi
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$rc" "$wall" "$rss" "$rounds" "$walked" "$places" \
  "${lnl:-NA}" "$pars" "${score:-NA}" | tee -a "$B/speed/results.tsv"
