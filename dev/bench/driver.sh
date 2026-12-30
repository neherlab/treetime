#!/usr/bin/env bash
# Usage: JOBS=6 driver.sh <jobs-file>   each line: <dataset> <N> <tool> <seed>
# A recorded timeout or tool failure is a completed attempt.
set -euo pipefail
scripts="$(dirname "${BASH_SOURCE[0]}")"
JOBS=${JOBS:-6}
if [[ ! $JOBS =~ ^[1-9][0-9]*$ ]]; then
  echo 'JOBS must be a positive integer' >&2
  exit 2
fi
failed=()
declare -A running=()

wait_for_build() {
  local pid
  if ! wait -n -p pid "${!running[@]}"; then
    failed+=("${running[$pid]}")
  fi
  unset 'running[$pid]'
}

while read -r ds n tool seed || [[ -n $ds ]]; do
  [[ -z "$ds" || "$ds" == '#'* ]] && continue
  case "$tool" in
    tt_build|tt_spr)
      if ((${#running[@]} >= JOBS)); then
        wait_for_build
      fi
      "$scripts/run_one.sh" "$ds" "$n" "$tool" "$seed" </dev/null &
      running[$!]="$ds $n $tool $seed"
      ;;
    *)
      # IQ-TREE and CMAPLE each request all eight threads.
      while ((${#running[@]})); do wait_for_build; done
      if ! "$scripts/run_one.sh" "$ds" "$n" "$tool" "$seed" </dev/null; then
        failed+=("$ds $n $tool $seed")
      fi
      ;;
  esac
done <"$1"
while ((${#running[@]})); do wait_for_build; done
if ((${#failed[@]} > 0)); then
  printf 'Jobs that run_one.sh could not run or record:\n' >&2
  printf '  %s\n' "${failed[@]}" >&2
  exit 1
fi
