#!/usr/bin/env bash
# Usage: score_all.sh
# Runs score_one.sh on every successful attempt without a score record. Continues after a failed scoring and then
# exits 1 if any scoring failed.
set -euo pipefail
scripts="$(dirname "${BASH_SOURCE[0]}")"
failed=()
for d in "$scripts"/../../.out/bench-large/runs/*/*/*/; do
  [[ -f $d/run.tsv && ! -f $d/score/score.tsv ]] || continue
  rc=$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "rc") c = i } NR == 2 && c { print $c }' "$d/run.tsv")
  [[ $rc == 0 ]] || continue
  if ! "$scripts/score_one.sh" "$d" </dev/null; then
    failed+=("$d")
  fi
done
if ((${#failed[@]} > 0)); then
  printf 'Scoring failed in:\n' >&2
  printf '  %s\n' "${failed[@]}" >&2
  exit 1
fi
