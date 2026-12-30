# Likelihood SPR benchmark rerun

On 2026-12-30, rebuilt `app-cli` in release mode at `a8effe3ed` (binary SHA-256 prefix `4af8ca656f66`) and repeated the [earlier benchmark](2026-12-29-spr-review.md#six-concurrent-single-thread-runs) (binary `ffc914f95da7`). The [benchmark driver](../../dev/bench/driver.sh) ran the same six jobs together on eight cores. Two additional 500-tip runs used seed 1 together after the six finished. Each process ran the following command with a separate 300 s cap.

```bash
treetime optimize --build-tree --tree-builder native-parsimony --no-indels \
  --spr --seed "$seed" -j 1 --verbosity debug -a "$alignment" --output-tree-nwk tree.nwk
```

These timings cover the build, initial fit, likelihood SPR and final optimization. They use the default model. A timeout records partial progress only. Rounds include empty searches and moves count accepted moves in completed rounds. Search time excludes application and verification. The alignment hashes were checked against the earlier records.

## Six concurrent builds

| Dataset | Tips | Seed | Old wall (s) | New wall (s) | Completed rounds, old → new | New moves | New first search (s) | Peak MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SARS-CoV-2 | 500 | 2 | 108.38 | 89.00 | 5 → 5 | 14 | 13.7 | 100 |
| SARS-CoV-2 | 500 | 3 | 86.41 | 95.65 | 7 → 7 | 19 | 8.4 | 104 |
| SARS-CoV-2 | 1,000 | 1 | >300 | >300 | 6 → 10 | 65 | 30.4 | 217 |
| mpox | 500 | 2 | >300 | >300 | 0 → 6 | 21 | 56.2 | 206 |
| mpox | 500 | 3 | >300 | >300 | 0 → 6 | 18 | 56.5 | 195 |
| mpox | 1,000 | 1 | >300 | >300 | 0 → 1 | 12 | 103.5 | 454 |

All six averaged 99% of one CPU. Six concurrent builds can still share memory bandwidth and affect clock speeds. The mpox runs show the clearest change in progress. Seed 3 finished SPR and timed out during final optimization. At 1,000 tips SARS-CoV-2 completed its first cycle, gaining 120.373 log units. The last three rounds each accepted one move and spent a total of 79.7 s searching for a combined gain of about 0.23. See the [late-round search issue](../issues/M-spr-late-round-search.md).

Halving mattered for SARS-CoV-2 seed 3. In round two the six selected moves predicted 13.91 but realised only 7.039. The best three realised 13.07 and were accepted.

## Seed 1 at 500 tips

SARS-CoV-2 finished in 48.24 s, previously 108.71 s. Both runs completed seven rounds and accepted 19 moves. The first mpox search took 26.6 s, previously 248.1 s. Both runs found 16 candidates, accepted five moves and gained 12.46 log units in round one. The earlier seed-1 jobs overlapped other work. The wall-time ratios include differences in machine load.

Mpox completed 10 rounds and accepted 27 moves before timing out, compared with one completed round previously. The first cycle gained 33.755. In the second cycle the only accepted move gained 0.001001, just above the 0.001 threshold. Its search and the following empty search took 52.0 s together. Both seed-1 processes averaged 99% CPU. No mpox run emitted a final tree within five minutes.

## Isolated first-round checks

After all builds finished, repeated [the serial JC69 checks](2026-12-29-spr-group-folding.md#verification-of-the-revised-implementation) with the same release test executable and fitted trees. These measure one round from a fixed tree and differ from the full commands above.

| Dataset, 500 tips | Previous search | New search | New application | Candidates | Accepted | Realised gain |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SARS-CoV-2 | 7.0 s | 6.5 s | 0.27 s | 18 | 6 | 38.162 |
| mpox | 45.4 s | 46.6 s | 2.8 s | 12 | 2 | 3.919 |

Both processes averaged 99% CPU. Candidate counts, accepted counts and gains matched the previous checks to the precision logged. The small timing differences are within the range where repeated runs would be needed to establish a change.

The local folder `.out/bench-large/a8effe3ed/` contains `results.tsv`, per-attempt records in `runs/`, and the isolated measurements in `mpox.log` and `ncov.log`. The rerun used a copy of the local benchmark scripts with an isolated output path and GNU time around timeout to record CPU and memory on timed-out jobs. The three completed tree hashes were checked against their records. The output trees were not independently rescored.
