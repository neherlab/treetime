#!/usr/bin/env bash
# Usage: driver.sh <jobs-file>   each line: <dataset> <N> <tool> <seed>
set -euo pipefail
scripts="$(dirname "${BASH_SOURCE[0]}")"
while read -r ds n tool seed; do
  [[ -z "$ds" || "$ds" == '#'* ]] && continue
  "$scripts/run_one.sh" "$ds" "$n" "$tool" "$seed"
done <"$1"
