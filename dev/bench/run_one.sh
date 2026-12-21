#!/usr/bin/env bash
# Usage: run_one.sh <dataset> <N> <tool> <seed>
# tools: tt_build | tt_spr | iqtree | cmaple | cmaple16
# Writes runs/<dataset>/<N>/<tool>_s<seed>/ with cmd.txt, log.txt, time.txt and, when the tool succeeds, tree.nwk.
# The last step writes run.tsv, the record of the attempt: a run directory without it holds no complete attempt.
# A failed or timed-out tool is a recorded result; the script fails only when it cannot run or record the attempt.
set -euo pipefail
export LC_ALL=C
B="$(realpath -m "$(dirname "${BASH_SOURCE[0]}")/../../.out/bench-large")"
ds=$1 n=$2 tool=$3 seed=$4
TIMEOUT=${TIMEOUT:-3600}
if [[ ! $ds =~ ^[[:alnum:]_-]+$ || ! $n =~ ^[1-9][0-9]*$ || ! $seed =~ ^[0-9]+$ || ! $TIMEOUT =~ ^[1-9][0-9]*$ ]]; then
  printf 'Expected a dataset name, positive size, tool and numeric seed, and TIMEOUT in whole seconds\n' >&2
  exit 2
fi
aln=$B/$ds/subsets/$n.fasta
out=$B/runs/$ds/$n/${tool}_s$seed
TT=$B/tools/treetime-2da9d25ce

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
  printf 'unknown tool %s\n' "$tool" >&2
  exit 2
  ;;
esac

aln_sha256=$(sha256sum <"$aln" | cut -d' ' -f1)
if ! builder=$(command -v "${cmd[0]}"); then
  printf 'Cannot find tree builder: %s\n' "${cmd[0]}" >&2
  exit 1
fi
builder_sha256=$(sha256sum <"$builder" | cut -d' ' -f1)
mkdir -p "$B/runs/$ds/$n"
mkdir "$out"
cd "$out"
attempt=$(</proc/sys/kernel/random/uuid)
start=$(date -u +%Y-%m-%dT%H:%M:%SZ)
printf '%q ' "${cmd[@]}" >cmd.txt
rc=0
timeout "$TIMEOUT" time -f 'wall_s %e\nrss_kib %M' -o time.txt "${cmd[@]}" </dev/null >log.txt 2>&1 || rc=$?
tree_sha256=
if ((rc == 0)); then
  case $tool in
  iqtree) cp iq.treefile tree.nwk ;;
  cmaple*) cp cm.treefile tree.nwk ;;
  esac
  if [[ $(sha256sum <"$aln" | cut -d' ' -f1) != "$aln_sha256" ]]; then
    printf '%s changed while the tree was being built\n' "$aln" >&2
    exit 1
  fi
  tree_sha256=$(sha256sum tree.nwk | cut -d' ' -f1)
fi
time_value() {
  [[ -f time.txt ]] || return 0
  awk -v key="$1" '$1 == key { value = $2 } END { print value }' time.txt
}
{
  printf 'attempt\tds\tn\ttool\tseed\tstart\trc\ttimeout_s\twall_s\trss_kib\ttree_sha256\taln_sha256\tbuilder_sha256\n'
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$attempt" "$ds" "$n" "$tool" "$seed" "$start" "$rc" \
    "$TIMEOUT" "$(time_value wall_s)" "$(time_value rss_kib)" "$tree_sha256" "$aln_sha256" "$builder_sha256"
} >run.tsv.part
mv run.tsv.part run.tsv
tail -n 1 run.tsv
