#!/usr/bin/env bash
# Usage: driver.sh <jobs-file>   each line: <dataset> <N> <tool> <seed>
# Runs jobs one at a time (each tool uses 8 threads), then scores each tree.
B=/home/richard/Projects/treetime/.out/bench-large
while read -r ds n tool seed; do
  [ -z "$ds" ] && continue
  case $ds in \#*) continue ;; esac
  $B/scripts/run_one.sh "$ds" "$n" "$tool" "$seed"
done < "$1"
