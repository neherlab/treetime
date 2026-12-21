#!/usr/bin/env bash
# Usage: score_one.sh <run_dir>   (run_dir = runs/<ds>/<N>/<tool>_s<seed>)
# Scores tree.nwk with treetime: Fitch parsimony, and the sequence
# log-likelihood of `optimize --max-iter 1 --no-indels` (branch lengths and
# a GTR model re-estimated with the topology fixed).
# Appends to runs/scores.tsv.
set -euo pipefail
scripts=$(realpath "$(dirname "${BASH_SOURCE[0]}")")
B=$(realpath "$scripts/../../.out/bench-large")
d=$(realpath "$1")
rel=${d#"$B"/runs/}
IFS=/ read -r ds n run <<<"$rel"
aln=$B/$ds/subsets/$n.fasta
TT=$B/tools/treetime-2da9d25ce
if [[ ! -s "$B/runs/scores.tsv" ]]; then
  printf 'ds\tn\trun\tparsimony\tlnl\twall\n' >"$B/runs/scores.tsv"
fi

pars=$(pixi run --manifest-path "$B/tools/env/pixi.toml" python -I "$scripts/fitch.py" "$d/tree.nwk" "$aln" | awk '{print $1}')
mkdir -p "$d/score"
cd "$d/score"
timeout "${TIMEOUT:-3600}" /usr/bin/time -v -o time.txt \
  "$TT" optimize -a "$aln" -t "$d/tree.nwk" --no-indels --max-iter 1 \
  -j 8 --verbosity debug -O . >log.txt 2>&1
lnl=$(grep -oE 'Iteration [0-9]+: likelihood [-0-9.e+]+' log.txt | tail -1 | awk '{print $NF}')
swall=$(awk '/Elapsed \(wall/ {print $NF}' time.txt)
printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$ds" "$n" "$run" "$pars" "$lnl" "$swall" | tee -a "$B/runs/scores.tsv"
touch complete
