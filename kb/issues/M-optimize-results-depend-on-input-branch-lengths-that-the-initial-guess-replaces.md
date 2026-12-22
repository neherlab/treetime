# The results of optimize depend on input branch lengths that the initial guess replaces

The help of `--initial-branch-lengths always` says that it estimates every branch length and replaces the input lengths. `optimize_graph` in `packages/treetime/src/optimize/pipeline.rs` first builds the partitions from the input lengths (`prepare_partitions`), runs a marginal update with those lengths, and only then applies the initial guess. The GTR model that it infers from the Fitch counts weights the time in each state by those input lengths (`Ti` in `get_mutation_counts_fitch`, `packages/treetime/src/partition/fitch/gtr_inference.rs`). So the inferred model, and with it the fitted lengths and the log-likelihood, can depend on lengths that the guess replaces.

Six-tip example at `a26316d`, one topology with two sets of input lengths, `optimize --no-indels --no-collapse-short-branches --no-merge-shared-mutations --no-hoist-reversions --initial-branch-lengths always --max-iter 10`, rows `ACGTACGTAAGG`, `ACGTACGTAAGC`, `ACGTTCGTAAGG`, `TCGTTCGTAAGG`, `TCGTTCGTCAGG`, `ACGAACGTAAGG` for a to f:

| Input tree | Best log-likelihood of the loop |
|---|---:|
| `((a:0.05,b:0.02):0.03,(c:0.04,(d:0.01,e:0.2):0.02):0.01,f:0.3);` | -37.42066499612363 |
| `((a:0.5,b:0.001):0.2,(c:0.01,(d:0.3,e:0.002):0.05):0.4,f:0.01);` | -37.40570578146823 |

The initial lengths that `--max-iter 0` writes also differ between the two inputs: the guess puts the change on `b` for the first and on `a` for the second.

> [!IMPORTANT]
> **Investigation required.** Measure how much of the difference comes from the inferred model, from the initial guess, and from the stop rule of the loop (an iteration that changes the log-likelihood by less than 0.1 ends it). The scorer of the large-scale benchmark (`dev/bench/score_one.sh`) uses `always` and can inherit this dependence on the lengths that each builder emits.

> [!IMPORTANT]
> **Decision required.** Should `always` replace only the starting lengths, as the help states, or also exclude the input lengths from model inference and the initial reconstruction? The two trees above show why this matters for comparisons.
