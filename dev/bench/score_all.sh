#!/usr/bin/env bash
B=/home/richard/Projects/treetime/.out/bench-large
for d in $(ls -d $B/runs/*/*/*_s*/ | sort -t/ -k8,8n); do
  [ -s "$d/tree.nwk" ] || continue
  [ -d "$d/score" ] && continue
  $B/scripts/score_one.sh "$d"
done
