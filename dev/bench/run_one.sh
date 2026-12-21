#!/usr/bin/env bash
# Usage: run_one.sh <dataset> <N> <tool> <seed>
# tools: tt_build | tt_spr | iqtree | cmaple | cmaple16
# Writes runs/<dataset>/<N>/<tool>_s<seed>/{tree.nwk,time.txt,log.txt,status}
set -euo pipefail
B="$(realpath -m "$(dirname "${BASH_SOURCE[0]}")/../../.out/bench-large")"
ds=$1 n=$2 tool=$3 seed=$4
if [[ ! $ds =~ ^[[:alnum:]_-]+$ || ! $n =~ ^[1-9][0-9]*$ || ! $seed =~ ^[0-9]+$ ]]; then
  echo "Expected a dataset name, positive size, tool and numeric seed" >&2
  exit 2
fi
aln=$B/$ds/subsets/$n.fasta
out=$B/runs/$ds/$n/${tool}_s$seed
TT=$B/tools/treetime-2da9d25ce
TIMEOUT=${TIMEOUT:-3600}

case $tool in
tt_build)
  cmd=("$TT" optimize --build-tree --tree-builder native-parsimony --no-indels
    --max-iter 0 --seed "$seed" -j 8 --verbosity debug
    -a "$aln" --output-tree-nwk tree.nwk)
  ;;
tt_spr)
  cmd=("$TT" optimize --build-tree --tree-builder native-parsimony --no-indels
    --regraft-radius 2 --regraft-slack 1 --seed "$seed" -j 8 --verbosity debug
    -a "$aln" --output-inferred-tree-nwk built.nwk --output-tree-nwk tree.nwk)
  ;;
iqtree)
  cmd=(iqtree3 -s "$aln" --fast -m GTR -T 8 --seed "$seed" --prefix iq -redo)
  ;;
cmaple)
  cmd=("$B/tools/cmaple32/build/cmaple" -aln "$aln" -nt 8 --seed "$seed" --prefix cm --overwrite)
  ;;
cmaple16)
  cmd=("$B/tools/cmaple/build/cmaple" -aln "$aln" -nt 8 --seed "$seed" --prefix cm --overwrite)
  ;;
*)
  echo "unknown tool $tool" >&2
  exit 2
  ;;
esac

mkdir -p "$B/runs/$ds/$n"
mkdir "$out"
cd "$out"
if [[ ! -s "$B/runs/summary.tsv" ]]; then
  printf 'ds\tn\ttool\tseed\trc\twall\trss_kb\n' >"$B/runs/summary.tsv"
fi
printf '%q ' "${cmd[@]}" >cmd.txt
rc=0
timeout "$TIMEOUT" /usr/bin/time -v -o time.txt "${cmd[@]}" >log.txt 2>&1 || rc=$?
echo "$rc" >status
if ((rc == 0)); then
  case $tool in
  iqtree) cp iq.treefile tree.nwk ;;
  cmaple*) cp cm.treefile tree.nwk ;;
  esac
fi
wall=$(awk '/Elapsed \(wall/ {print $NF}' time.txt)
rss=$(awk '/Maximum resident/ {print $NF}' time.txt)
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$ds" "$n" "$tool" "$seed" "$rc" "$wall" "$rss" | tee -a "$B/runs/summary.tsv"
