#!/usr/bin/env bash
# Usage: score_one.sh <run_dir>   (run_dir = runs/<ds>/<N>/<tool>_s<seed>)
# Scores the tree of a successful attempt of run_one.sh on its own topology:
# - parsimony: the Fitch score of fitch.py
# - lnl: the sequence log-likelihood of `treetime optimize --no-indels` with collapse, merge and hoist off, from
#   branch lengths estimated from the data, to the convergence rule of the loop; the score is the best evaluation
#   of the loop, whose state optimize restores for its outputs, read at full precision from its trace log
# Fails unless the scoring run kept the clades of the tree and the tip names match the alignment one to one.
# Writes score/ in the run directory and refuses to replace one; score/score.tsv, written last, is the record.
set -euo pipefail
export LC_ALL=C
scripts=$(realpath "$(dirname "${BASH_SOURCE[0]}")")
B=$(realpath "$scripts/../../.out/bench-large")
d=$(realpath "$1")
TT=$B/tools/treetime-2da9d25ce
TIMEOUT=${TIMEOUT:-3600}

run_field() {
  awk -F'\t' -v key="$1" 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == key) c = i } NR == 2 && c { print $c }' \
    "$d/run.tsv"
}

best_lnl() {
  awk -F'\t' '
    function number(x) { return x ~ /^-?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][-+]?[0-9]+)?$/ && tolower(sprintf("%g", x + 0)) !~ /inf|nan/ }
    NR == 1 {
      for (i = 1; i <= NF; i++) column[$i] = i
      lh = column["log_lh"]
      indel = column["log_lh_indel"]
      if (!lh || !indel) bad = "no columns log_lh and log_lh_indel: " $0
      next
    }
    bad == "" && !(number($lh) && number($indel) && $indel + 0 == 0) {
      bad = "evaluation " NR - 1 " is not finite or has an indel term: " $0
    }
    bad == "" && (best == "" || $lh + 0 > best + 0) { best = $lh }
    END {
      if (bad == "" && best == "") bad = "no evaluation"
      if (bad != "") { print FILENAME ": " bad > "/dev/stderr"; exit 1 }
      print best, NR - 1
    }' "$1"
}

time_value() {
  awk -v key="$1" '$1 == key { value = $2 } END { print value }' time.txt
}

if [[ ! -f $d/run.tsv ]]; then
  printf '%s has no run.tsv: it holds no complete attempt of run_one.sh\n' "$d" >&2
  exit 1
fi
attempt=$(run_field attempt)
ds=$(run_field ds)
n=$(run_field n)
rc=$(run_field rc)
tree_sha256=$(run_field tree_sha256)
if [[ $rc != 0 ]]; then
  printf '%s: the build exited with status %s, so it has no tree to score\n' "$d" "$rc" >&2
  exit 1
fi
if [[ $(sha256sum <"$d/tree.nwk" | cut -d' ' -f1) != "$tree_sha256" ]]; then
  printf '%s/tree.nwk differs from the tree that the attempt recorded\n' "$d" >&2
  exit 1
fi
aln=$B/$ds/subsets/$n.fasta
aln_sha256=$(run_field aln_sha256)
if [[ $(sha256sum <"$aln" | cut -d' ' -f1) != "$aln_sha256" ]]; then
  printf '%s differs from the alignment that the attempt recorded\n' "$aln" >&2
  exit 1
fi
mkdir "$d/score"
cd "$d/score"
cmd=("$TT" optimize -a "$aln" -t "$d/tree.nwk" --no-indels
  --no-collapse-short-branches --no-merge-shared-mutations --no-hoist-reversions
  --initial-branch-lengths always --max-iter 10 -j 8 --verbosity debug
  --output-tracelog trace.tsv --output-tree-nwk scored.nwk)
printf '%q ' "${cmd[@]}" >cmd.txt
rc=0
timeout "$TIMEOUT" time -f 'wall_s %e\nrss_kib %M' -o time.txt "${cmd[@]}" </dev/null >log.txt 2>&1 || rc=$?
if ((rc != 0)); then
  printf '%s: the scoring run exited with status %s; see %s/score/log.txt\n' "$d" "$rc" "$d" >&2
  exit 1
fi
wall_s=$(time_value wall_s)
rss_kib=$(time_value rss_kib)
best=$(best_lnl trace.tsv)
read -r lnl evaluations <<<"$best"
fitch=$(pixi run --manifest-path "$B/tools/env/pixi.toml" python -I "$scripts/fitch.py" \
  "$d/tree.nwk" "$aln" --same-clades scored.nwk)
read -r parsimony tips columns <<<"$fitch"
if [[ $(sha256sum <"$aln" | cut -d' ' -f1) != "$aln_sha256" || $(sha256sum <"$d/tree.nwk" | cut -d' ' -f1) != "$tree_sha256" ]]; then
  printf 'A scoring input changed while scoring %s\n' "$d" >&2
  exit 1
fi
scorer_sha256=$(sha256sum <"$TT" | cut -d' ' -f1)
{
  printf 'attempt\ttree_sha256\taln_sha256\tscorer_sha256\tparsimony\ttips\tcolumns\tlnl\tevaluations\twall_s\trss_kib\tcmd\n'
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$attempt" "$tree_sha256" "$aln_sha256" \
    "$scorer_sha256" "$parsimony" "$tips" "$columns" "$lnl" "$evaluations" "$wall_s" "$rss_kib" "$(<cmd.txt)"
} >score.tsv.part
mv score.tsv.part score.tsv
tail -n 1 score.tsv
