#!/usr/bin/env bash
# Reproduce the two high-severity regraft faults filed on 2026-12-19, with the binary of the
# commit that filed them (21ba4d179; its code is that of the benchmark binary 2da9d25ce).
#
# Usage: repro_regraft_faults.sh lassa|mpox
#
#   lassa  kb/issues/H-optimize-regraft-sparse-edge-profile-pairing-underflows.md
#          data/lassa/L/200 (184 sequences), seed 1; fails in about 1.5 minutes with
#          "Listed and paired sites exceed the subtree group count"
#   mpox   kb/issues/H-optimize-regraft-path-states-reject-n-at-scale.md
#          10,000 mpox genomes of the large-scale benchmark, seed 1; fails in about 16 minutes
#          with "When accessing alphabet index: Unknown character: 'N' (code 78)"
#
# The binary is built once from a detached worktree under .out/repro/ and reused. Each run
# writes cmd.txt, log.txt, time.txt and status to .out/repro/runs/<case>/.
set -euo pipefail
export LC_ALL=C
COMMIT=21ba4d179
REPO=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
R=$REPO/.out/repro
TT=$R/treetime-$COMMIT
case_name=${1:?usage: $0 lassa|mpox}

case $case_name in
lassa | mpox) ;;
*)
  printf 'unknown case %s\n' "$case_name" >&2
  exit 2
  ;;
esac

if [ ! -x "$TT" ]; then
  [ -d "$R/src-$COMMIT" ] || git -C "$REPO" worktree add --detach "$R/src-$COMMIT" "$COMMIT" || exit 1
  (cd "$R/src-$COMMIT" && CARGO_TARGET_DIR=$R/target cargo build --locked --release --bin treetime) || exit 1
  cp "$R/target/release/treetime" "$TT"
fi

out=$R/runs/$case_name
mkdir -p "$R/runs"
mkdir "$out"
cd "$out"
case $case_name in
lassa)
  xz -dc "$REPO/data/lassa/L/200/aln.fasta.xz" >aln.fasta
  cmd=("$TT" optimize --build-tree --tree-builder native-parsimony --no-indels
    --regraft-radius 8 --max-iter 30 --regraft-slack 1 --seed 1 -j 8 --verbosity debug
    -a aln.fasta --output-inferred-tree-nwk built.nwk --output-tree-nwk tree.nwk)
  expect="Listed and paired sites exceed the subtree group count"
  ;;
mpox)
  aln=$REPO/.out/bench-large/mpox/subsets/10000.fasta
  [ -f "$aln" ] || {
    echo "missing $aln (see kb/reports/2026-12-19-large-scale-tree-building-benchmark.md)" >&2
    exit 1
  }
  cmd=("$TT" optimize --build-tree --tree-builder native-parsimony --no-indels
    --regraft-radius 2 --regraft-slack 1 --seed 1 -j 8 --verbosity debug
    -a "$aln" --output-inferred-tree-nwk built.nwk --output-tree-nwk tree.nwk)
  expect="Unknown character: 'N'"
  ;;
esac

printf '%q ' "${cmd[@]}" >cmd.txt
rc=0
/usr/bin/time -v -o time.txt "${cmd[@]}" >log.txt 2>&1 || rc=$?
echo "$rc" >status
wall=$(grep "Elapsed (wall" time.txt | awk '{print $NF}')
if grep -qF "$expect" log.txt; then
  echo "$case_name: reproduced (exit $rc, $wall): $expect"
else
  echo "$case_name: NOT reproduced (exit $rc, $wall); see $out/log.txt"
  exit 1
fi
