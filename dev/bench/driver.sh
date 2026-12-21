#!/usr/bin/env bash
# Usage: driver.sh <jobs-file>   each line: <dataset> <N> <tool> <seed>
# Runs every job, also after one that run_one.sh could not run or record, and then exits 1 if any such job exists.
set -euo pipefail
scripts="$(dirname "${BASH_SOURCE[0]}")"
failed=()
while read -r ds n tool seed || [[ -n $ds ]]; do
  [[ -z "$ds" || "$ds" == '#'* ]] && continue
  if ! "$scripts/run_one.sh" "$ds" "$n" "$tool" "$seed" </dev/null; then
    failed+=("$ds $n $tool $seed")
  fi
done <"$1"
if ((${#failed[@]} > 0)); then
  printf 'Jobs that run_one.sh could not run or record:\n' >&2
  printf '  %s\n' "${failed[@]}" >&2
  exit 1
fi
