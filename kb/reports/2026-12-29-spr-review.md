# Review of likelihood SPR in optimize

Reviewed `3e03a8b68` on 2026-12-29, including the [optimizer integration](https://github.com/neherlab/treetime/blob/82ac392bed0aba6d56970108f5b9b1998535f371/kb/proposals/spr-in-optimize.md), sparse placement, selection, regrafting and the handoff to the final objective. The recommendations apply to likelihood SPR. The separate parsimony builder supplied the benchmark starting trees.

## Priority order

| Priority | Issue | Evidence |
| --- | --- | --- |
| H | Handle unary parents (fixed in `8e7cce30e`) | A supported input tree fails with an internal error during SPR. |
| H | Require realised gain (fixed in `0602a2931`) | A negative threshold admitted repeated losses. The default threshold protects against this case. |
| M | Evaluate the last fit (fixed in `46bf53fda`) | With one iteration, the search starts before any length update takes effect. |
| M | Poll cancellation within search (fixed in `d48848fec`) | A whole search can run between checks. |
| M | Reuse shortlist messages (fixed in `7c9ff0512`: fitted places are scored on their rows) | The last two walks rebuild the same paths for the same targets. |
| M | [Reduce late-round scans](../issues/M-spr-late-round-search.md) (measured 2026-12-30, policy still to test) | Empty rounds accounted for 37% of search time in the SARS-CoV-2 run. |
| M | Release rejected trials (fixed in `4c945f9f3`) | Failed trials overlap retries. Peak memory impact needs measurement. |
| M | Audit distinct attachments (measured 2026-12-30: filling three distinct places changes no gain on ebola_362 or rsv_a_1000 and 0.001 on ncov_500, for 10 % to 50 % more search; heuristic kept) | Three slots can represent one node. The effect on final likelihood is open. |
| N | Report search progress (fixed in `d48848fec`) | The mpox run went over three minutes without a round result. |

First protect the acceptance and starting-state invariants. For performance, start with reusing the shortlisted messages. This preserves the candidate set and can be compared directly against the current walk. Measure any change to which candidates are visited separately, including [staged folding](../proposals/spr-staged-folding.md).

## Six-tip reproduction

Run from an empty scratch directory with the release binary on PATH. The fixture uses arbitrary letters and two trees that differ only by the unary parent above a.

```bash
python3 - <<'PY'
from pathlib import Path
Path("test.fa").write_text("".join(
    f">{name}\n" + "ACGT"*50 + base*10 + "\n"
    for name, base in zip("abcdef", "AACCGG")
))
tree = "(((a:0.1):0.1,c:0.1):0.1,((b:0.1,d:0.1):0.1,(e:0.1,f:0.1):0.1):0.1);\n"
Path("unary.nwk").write_text(tree)
Path("binary.nwk").write_text(tree.replace("(a:0.1):0.1", "a:0.1"))
PY
run_spr_case() {
  local tree=$1 output=$2
  shift 2
  treetime optimize -j 1 --no-indels -a test.fa -t "$tree.nwk" \
    --output-tree-nwk "$output.nwk" --verbosity debug "$@"
}
run_spr_case unary control --max-iter 1
run_spr_case unary failure --max-iter 1 --spr --spr-max-cycles 2
run_spr_case binary one --max-iter 1 --spr --spr-max-cycles 2
run_spr_case binary two --max-iter 2 --spr --spr-max-cycles 2
run_spr_case binary loss --max-iter 2 --spr --spr-max-cycles 2 --spr-min-gain=-1
```

The second command exits 1. The next two start cycle 1 at −561.870 and −430.318 respectively. The last accepts a negative gain in round 5. Its second cycle accepts ten moves for no net change at three decimals. The CLI rejected NaN during configuration parsing. The library also needs its own validation.

## Search cost

The [benchmark runner](../../dev/bench/run_one.sh) ran `ncov 500 tt_spr 1` with one TreeTime thread, the existing release binary, `--spr --no-indels`, the default search settings and a 300 s cap. The alignment was a prefix of the new 200,000-genome sample, seed 20261218. Nextclade was active concurrently. Treat elapsed times as diagnostic. The run used 106,996 KiB peak RSS and took 108.71 s including building and final optimization.

| Cycle | Round | Candidates | Accepted | Realised gain | Search (s) | Apply (s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 20 | 8 | 50.78 | 19.4 | 0.456 |
| 1 | 2 | 16 | 4 | 18.73 | 8.8 | 0.391 |
| 1 | 3 | 9 | 4 | 6.907 | 8.9 | 0.386 |
| 1 | 4 | 2 | 2 | 0.5624 | 9.2 | 0.390 |
| 1 | 5 | 1 | 1 | 0.02874 | 9.3 | 0.433 |
| 1 | 6 | 0 | 0 | 0 | 10.1 | <0.001 |
| 2 | 1 | 0 | 0 | 0 | 22.3 | <0.001 |

The first cycle gained 77.004. Refitting added 0.948 before the second cycle. All five batches passed on the first attempt. The first predicted 50.73 and realised 50.78. This run gives little reason to widen conflict footprints. It does not exercise retry memory. Search took 88.0 s and application about 2.06 s. Even perfect application speed would save less than 2% of total time here. The two empty scans occurred on different fitted states, so simply dropping the second would risk missing gains.

## What to preserve

- **Search.** The walk carries temporary outside messages over the paths to candidate edges. Stored directions off the path remain reusable. Zero slack retains tied cheapest moves. It compares against the cheapest eligible move, so it does not enforce a global parsimony bound relative to staying. Lengths are shared across partitions and each partition uses its own transition model. The parsimony, likelihood and fit stages sum evidence before choosing the move.
- **Missing data.** Preserve ancestral range counts and insertion changes in `path_states.rs`. Removing sites only at the final product leaves their earlier normalization contributions in the messages. Test any reuse against the dense oracle for internal deletions, ambiguity and clade-wide missing data.
- **Batch editing.** The editor suppresses the newly unary parent after a binary prune, handles a binary root separately and adds a vertex at a polytomy. It reconstructs local states, propagates changed ranges until the comparison stabilises and normalises touched indels across partition boundaries. The rejected trial leaves the original tree available. A full marginal pass checks the batch before adoption.
- **Optimization.** Keep the sequence objective during search and restart history before the final objective. Compare log likelihoods only within the same objective. The [earlier round experiments](2026-12-29-spr-rounds.md) support using the current tree as baseline when its lengths have actually been fitted.

## Validation and inputs

The existing release test executable ran the filters `marginal::sparse::` and `test_spr_refinement` with one test thread. 299 tests passed, none failed and six were ignored. Five ignored tests are optional measurements. The sixth covers [root polytomy storage](../issues/N-sparse-root-polytomy-keeps-more-contribution-entries.md). Tests covered mixed rates, reordered partitions, dense placement likelihoods, applied batches, partitioned indels and rebuilding from leaves. The three six-tip checks above are additional CLI experiments. The unary failure also occurred with the default iteration budget after one accepted move.

The existing CLI and test binaries predate the final documentation commit. Their SHA-256 prefixes are `ffc914f95da7401b` and `6f76b2e65f9fd8a4`, respectively. Local logs are in `.out/bench-large/review/` and `.out/bench-large/runs/`. These runs did not independently score the output trees or use IQ-TREE.

The [input procedure](../../dev/bench/README.md#prepare-benchmark-alignments) used Nextstrain snapshots dated December 27 for SARS-CoV-2 and December 23 for mpox. Files are local under `.out/bench-large/` with the downloaded input hashes in `inputs.sha256`. The samples differ from the earlier benchmark because both the snapshots and the coverage requirement changed.

| Dataset | Input | No alignment or unmatched QC | Bad QC | Below 80% after QC | Eligible | Largest sample |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SARS-CoV-2 | 9,448,588 | 1 | 579,939 | 40 | 8,868,608 | 200,000 |
| mpox | 15,370 | 119 | 2,032 | 630 | 12,589 | 12,589 |

All 15 FASTA subsets passed independent checks of prefix nesting, count, unique identifiers, aligned length, called bases and QC against the source tables. Both mpox records with alignment band warnings were classified as bad and excluded.

## Mpox smoke test

The same single-thread command on 500 mpox genomes completed one round before the 300 s timeout (exit 124). The first round spent **248.1 s searching and 2.3 s applying**. Of 16 candidates, five were chosen and all five accepted on the first attempt. Predicted and realised gains both rounded to 12.46. No final tree or converged score was produced. The first part overlapped the sparse tests.

This makes mpox a useful first profiling target. Capture per-prune costs for the parsimony walk, starting scores, row gathering, fitting and final scoring, together with neighbourhood size and range counts. The round timings alone do not identify which of these dominates. Use the same 500 records, seed and five-minute limit to compare the first round before and after any change.

## Six concurrent single-thread runs

The [driver](../../dev/bench/driver.sh) started six `tt_spr` processes together on the eight-core host. All used the same binary and a 300 s per-process limit. The inputs were the 500-tip subsets with seeds 2 and 3 and the 1,000-tip subsets with seed 1 for each dataset. The two smaller SARS-CoV-2 jobs completed in 108.38 and 86.41 s respectively. The 1,000-tip SARS-CoV-2 job completed six rounds before timeout. All three mpox jobs timed out without logging a completed round.

Use these results for throughput and progress checks. The different seeds and changing concurrency during the run prevent isolating the timing penalty of parallel execution. Use `JOBS=1` for isolated timing.

## Comparison with the December 19 benchmark

The historical report in `git show 3cba229e2:kb/reports/2026-12-19-large-scale-tree-building-benchmark.md` gives whole-command elapsed times. At 500 SARS-CoV-2 tips the median increased from 4 s to 108 s. At 500 mpox tips it increased from 32 s to over 300 s. At 1,000 SARS-CoV-2 tips the earlier median was 10 s and the one new attempt exceeded 300 s. At 1,000 mpox tips the old median was already 300 s, so the new cutoff cannot resolve that comparison.

The old `regraft_round.rs::propose_moves` used Rayon across prune edges, with eight threads in that benchmark. The current `rounds.rs::candidates` iterates serially. Six processes improve throughput across trees but give each search only one worker. Radius and slack changed from 2 and 1 to 10 and 0. Inputs and concurrent load also changed. These ratios describe the measured workflows. To isolate cost per prune, compare one worker on identical input trees and alignments, record reached and scored edges and fitted targets, and vary radius separately. Compare accepted gains alongside time.

## Native parsimony baseline

Reran the historical `tt_build` command on the new subsets, one process at a time with eight threads and seeds 1, 2 and 3. The local release binary had changed since the SPR trials (SHA-256 prefix `21f12febe51722f2`). Logs and GNU time results are under `.out/bench-large/parsimony.tpTZuI/`. Times include all of `optimize --build-tree --tree-builder native-parsimony --no-indels --max-iter 0`, including work after the native builder returns.

| Dataset | Tips | Earlier median (s) | Current times (s) | Current median (s) |
| --- | ---: | ---: | --- | ---: |
| SARS-CoV-2 | 500 | 1 | 1.19, 1.57, 1.24 | 1.24 |
| SARS-CoV-2 | 1,000 | 2 | 2.66, 3.46, 3.09 | 3.09 |
| mpox | 500 | 3 | 4.65, 4.13, 4.45 | 4.45 |
| mpox | 1,000 | 7 | 11.80, 12.27, 12.32 | 12.27 |

These increases are much smaller than the observed slowdown with likelihood SPR. The earlier timings were rounded to whole seconds and the input snapshots changed. The table cannot isolate a regression in the native builder itself.
