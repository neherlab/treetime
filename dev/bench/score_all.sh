#!/usr/bin/env bash
# Usage: score_all.sh
set -euo pipefail
scripts="$(dirname "${BASH_SOURCE[0]}")"
for d in "$scripts"/../../.out/bench-large/runs/*/*/*_s*/; do
  [[ -s "$d/tree.nwk" && ! -f "$d/score/complete" ]] || continue
  "$scripts/score_one.sh" "$d"
done
