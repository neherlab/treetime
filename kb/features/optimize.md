# Branch Length Optimization

v0 has no standalone optimize command. `TreeAnc.optimize_tree()` and `optimize_tree_marginal()` perform branch length optimization inline during timetree ([packages/legacy/treetime/treetime/treetime.py#L243](../../packages/legacy/treetime/treetime/treetime.py#L243)). v1 shares the per-edge optimizer between the standalone `optimize` command and the `timetree` pre-loop.

## Standalone Command (v1-only)

- [x] `optimize` command with `--tree`, `--alignment`, `--output-all`; `--build-tree` builds the tree from the alignment instead of `--tree` (v1 only)
- [x] Dense or sparse [partition setup](representation.md#partitions), selected by `--representation` for the whole run
- [x] Several partitions share the branch lengths, with one relative rate per partition (`--partition-rates`, only with two or more partitions, default `estimate`: a rate step and a site-weighted normalization after each iteration; `equal` fixes every rate at 1; all rates normalized once before the first iteration when any partition has the model `infer`) and one indel rate per file in one combined Poisson term, with the indel events of a split file counted once ([kb/decisions/multi-alignment-partitions.md](../decisions/multi-alignment-partitions.md))
- [x] Short-branch floors use the total length of all files
- [x] Tips without a sequence in a file are filled as unknown; the run stops when a file misses more than a third of the tips unless `--allow-missing-sequences` is set
- [x] Initial branch-length guess from substitution counts divided by effective length, with fallbacks for indels or no comparable sites ([packages/treetime/src/optimize/dispatch.rs#L236-L252](../../packages/treetime/src/optimize/dispatch.rs#L236-L252))
- [x] `--initial-branch-lengths` flag: `auto` (selective fill, replaces zero when the indel term requires a positive length), `always` (overwrite all), `never` (error on missing, non-finite or negative lengths, and on zero when the indel term requires a positive length)
- [x] Output Newick and Nexus trees with the branch mutations (Nexus always, Newick with `--newick-annotations beast` or `nhx`)
- [x] Model document (`--output-model`): the unit of branch length (`substitutions-per-site`), the alignment files with their number, path, sites and indel rate, and one model entry per partition with its number, name, alignment number, sites, site ranges, state characters
- [x] Augur-compatible node data JSON (`optimize.node-data.json`, `--output-node-data`): per-node optimized `branch_length` plus `alignment` and, for an input tree, `input_tree` metadata, for use like `augur refine` without `--timetree`

## Rerooting (v1-only, date-free)

The optimize command has no sampling dates, so only date-free rooting policies are available. Rerooting is opt-in; the input root is kept by default.

- [x] `--reroot=min-dev`: minimize the variance of root-to-tip distances with the edge search at a fixed rate of zero, every tip counted ([kb/algo/reroot.md](../algo/reroot.md)). This implements v0's documented fixed-zero-slope meaning; actual v0 candidate scoring retains an estimated-rate term ([kb/v0-errata/clock-min-dev-fixed-slope-score.md](../v0-errata/clock-min-dev-fixed-slope-score.md)).
- [x] `--reroot=midpoint`: root at the middle of the longest tip-to-tip path, as `augur refine --root mid_point` (Biopython `Tree.root_at_midpoint()`) does ([kb/algo/reroot.md](../algo/reroot.md), "Midpoint Rooting")
- [x] `--outgroup=A,B,...`: root at the middle of the branch above the MRCA of the named tips in the unrooted tree, no scoring; a repeated reroot keeps the root ([kb/decisions/reroot-named-node-at-unrooted-branch-middle.md](../decisions/reroot-named-node-at-unrooted-branch-middle.md)).
- [x] `--keep-root`: explicit form of the default (keep the input root); mutually exclusive with the reroot options.
- [x] Date-dependent methods (`least-squares`, `oldest`) rejected at argument validation
- [x] Reroot once right after the initial guess, on the starting branch lengths, then partition reconciliation and branch-length optimization in the main loop ([kb/decisions/reroot-date-free-methods-root-once.md](../decisions/reroot-date-free-methods-root-once.md))

## Per-Edge Likelihood

v0 uses Brent's method (`scipy.optimize.minimize_scalar`) in sqrt(t) space with Hamming distance bracket. v1 offers two methods via `--optimizer`: Brent and Newton-Raphson, both in $\sqrt{t}$ space. Default is `brent` (matches v0). Both v0 and v1 use eigendecomposition-based likelihood (`expQt = V diag(exp(lambda*t)) V_inv`).

- [x] Eigenvalue-space coefficient caching (dense: `msg.dot(V) * msg.dot(V_inv.T)`, sparse: per-site with multiplicity)
- [x] Analytical first and second derivatives (v1-only, v0 uses derivative-free Brent)
- [x] Newton's method in sqrt(t) space (`solve_newton`, safeguarded by a slope bracket and bisection, max 50 inner iterations, step in `[s - sqrt(s^2 + 1), s]`, absolute tolerance floor 1e-8, reduces indel Hessian singularity from O(1/t^2) to O(1/t))
- [x] Brent's method in sqrt(t) space (`solve_brent`, derivative-free via `argmin` solver `BrentOpt`, default; the bracket and tolerances differ from v0: [kb/issues/M-optimize-brent-setup-differs-from-v0.md](../issues/M-optimize-brent-setup-differs-from-v0.md))
- [x] Per-edge optimization method selection (`--optimizer`: `brent` default, `newton`)
- [x] Grid search for zero-boundary reconciliation (100 points, log-spaced grid with 0.5 subs/site minimum upper bound)
- [x] Zero branch length short-circuit (no counted indels, zero admissible, one certified decay rate shared by all contributions, finite negative substitution derivative at zero; [kb/decisions/optimize-model-aware-zero-branch-shortcut.md](../decisions/optimize-model-aware-zero-branch-shortcut.md))
- [x] `compute_derivatives` flag to skip substitution derivative computation for log-likelihood-only evaluation
- [x] Typed aggregate likelihood results and convergence history (`LogLh`), with native `f64` derivative kernels
- [x] Collect dense contribution (`PartitionMarginalDense`)
- [x] Collect sparse contribution (`PartitionMarginalSparse`, multiplicity-weighted)
- [x] `evaluate_partitions()` sums the contributions of [partitions of the same representation](../../packages/treetime/src/partition/set.rs#L101-L116)
- [ ] Regularization penalty for profile-based optimization (v0: `exp(s^4/10000)` with `s = sqrt(t)` prevents unbounded growth)
- [ ] Hamming distance fallback when optimization fails (v0 falls back to observed distance)

## Convergence Loop

- [x] Iterative marginal reconstruction + optimization loop bounded by `--max-iter`
- [x] Early stop when absolute log-likelihood change is below `--tolerance`
- [x] Oscillation detection: stop when absolute 2-step log-likelihood difference is below `--tolerance`
- [x] From the third evaluation on one topology, stop if the log-likelihood falls from the previous peak and neither tolerance check applies ([packages/treetime/src/optimize/loop_history.rs#L108-L127](../../packages/treetime/src/optimize/loop_history.rs#L108-L127))
- [x] Damping in marginal loop (`--damping`, `new*(1-d^i) + old*d^i` as in v0; default 0, v0 default 0.75: [kb/decisions/optimize-damping-disabled-by-default.md](../decisions/optimize-damping-disabled-by-default.md))
- [x] Damping floor (`DAMPING_FLOOR = 0.01`) prevents fully undamped late iterations when `--damping` is above 0
- [ ] Progressive per-iteration tolerance tightening (v0: `tol = 1e-8 + 0.01^(i+1)`, coarse early, tight late)
- [x] Bifurcating root special handling: v0 optimizes the combined length of the root children and keeps their ratio; v1 does the same for every chain of edges in series, single-child nodes included ([kb/decisions/optimize-series-edges-joint-sum.md](../decisions/optimize-series-edges-joint-sum.md))
- [ ] Convergence by sequence change count (v0 joint mode: stops when zero nucleotides change)

## Topology Cleanup (v1-only)

On a single tree with the default topology settings, once per iteration, `fn prune_and_merge_in_loop()` simplifies the tree, and once after the loop `fn collapse_short_internal_edges()` removes the short internal edges. The merge, hoist, and retirement steps read per-edge mutation lists, which only sparse partitions carry, so they are inert under a dense-only run.

- [x] Zero-optimal edge collapse: every internal edge that the per-edge optimizer drove to exactly zero is contracted into a polytomy, also when it carries Fitch substitutions or indels, because the transition matrix at length zero is the identity. An edge stays only when its indel term enters the likelihood and needs a positive length (not under `--no-indels`). The Fitch substitutions, marginal estimates, and indels of the edge move to its child edges; a composed Fitch substitution at a site where the child subtree has no data is dropped
- [x] Short-branch collapse after the loop: on the final branch lengths, every internal edge shorter than $0.1/L$ ($L$ is the number of sites of all partitions) whose marginal reconstruction places no substitution and no gap change on it in any partition is contracted; no merge or hoist follows. The v0 `prune_short_branches()` test of the probability at zero skips pairs with a gap by default ([packages/legacy/treetime/treetime/gtr.py#L751](../../packages/legacy/treetime/treetime/gtr.py#L751)). v1 keeps a short edge if it carries an indel ([packages/treetime/src/optimize/topology/collapse.rs#L106-L114](../../packages/treetime/src/optimize/topology/collapse.rs#L106-L114)). The timetree pre-loop applies the same rule through the same function, `fn collapse_short_internal_edges()`
- [x] Shared-mutation merge: siblings in a polytomy that share substitutions are grouped under a new internal node (`fn merge_single_polytomy()`). A substitution counts only when Fitch and the marginal reconstruction both place it on the edge (`fn SparseReconstruction::supported_fitch_subs()`); an edge without a marginal estimate, as in `prune`, keeps all its Fitch substitutions. Indels count only when they enter the likelihood, so `--no-indels` merges on substitutions only. A group of all children of a node is never merged, because it would leave a single-child node
- [x] Merge ledger: a merge stays only while the optimizer keeps its new edge above length zero. When the collapse removes the edge into a helper node of a merge, `struct MergeLedger` records the set of its children as rejected, and no later merge of the run groups the same children, under any parent. `prune` starts with an empty ledger
- [x] Reversion hoist: when a child edge reverts a substitution on the node's parent edge, a new node is inserted grouping that child with its sibling subtree, lifting the non-reverted substitutions above it. Removes one mutation per reverted position and adds none; branch lengths split proportionally to preserve root-to-node distances. A reversion counts only when Fitch and the marginal reconstruction share both substitutions. When the hoist leaves the node with one child, its parent edge is collapsed, which cancels the last reversion ([kb/decisions/optimize-polytomy-reversion-resolution.md](../decisions/optimize-polytomy-reversion-resolution.md))
- [x] Helper-node retirement: mutation-free edges to nodes created during the routine are collapsed, dissolving the transient helpers the merge and hoist leave behind. Under `--no-indels` an edge with only indels is mutation-free
- [x] Sparse data of new nodes: a node that a merge or a hoist creates takes its gap, unknown, and non-character ranges from its children, and its composition from the sequence of the node above it with the substitutions of its new edge (`fn new_node_obs()`)
- [x] Per-step toggles: `--no-collapse-short-branches`, `--no-merge-shared-mutations`, `--no-hoist-reversions` disable individual steps (all default on, so output is unchanged without them). Carried in-memory as `TopologyOps` on `OptimizeLoopSettings`. `--no-collapse-short-branches` disables both collapses. Merge and hoist are sparse-only, so `--no-merge-shared-mutations` and `--no-hoist-reversions` together with `--representation dense` stop the run with an argument error. When collapse is disabled the optimizer may leave zero-length internal edges in the output; they are kept as-is

The merge, hoist, and retire steps form one per-polytomy routine (`fn resolve_polytomies()`) run every iteration and repeated until no step changes the polytomy or the node disappears.

- [x] Stop rule on one topology: `struct TopologyHistory` clears the log-likelihood history and the best iteration on every topology change, so the convergence, oscillation, and decrease checks compare iterations of the current topology only. A non-finite log-likelihood stops the loop at once
- [x] Best iteration on one topology: the loop returns the branch lengths, partition rates, and indel rates of the best iteration of the final topology, and excludes the evaluation immediately after post-fit cleanup from the best iteration because new edges still have their start lengths
- [x] Final branch-length step: when the iteration limit ends the loop directly after a topology change, one more branch-length optimization and marginal update run without topology cleanup. Every edge of the result is then optimized on the final topology at least once, except that the post-loop collapse adds lengths below $0.1/L$ to child edges

## SPR Refinement (v1-only, experimental)

`--spr` refines the topology by subtree prune-and-regraft moves before the final phase of the loop ([optimizer loop](../../packages/treetime/src/optimize/run_loop.rs), measurements in [kb/reports/2026-12-29-spr-rounds.md](../reports/2026-12-29-spr-rounds.md)). Off by default; without it the loop is unchanged.

- [x] Flags: `--spr`, `--spr-min-gain` (least gain of a move over the tree, default 1e-3), `--spr-radius` (edges from the pruned subtree that the search scores, default 10), `--spr-max-cycles` (default 10). Carried as `SprSettings` in `OptimizeLoopSettings::spr`
- [x] Control flow (`fn spr_refinement()`): branch-length and rate optimisation by the iterations of the loop, then cycles. A cycle settles the state, runs rounds until one accepts nothing, at most 10 (`SPR_ROUNDS_PER_CYCLE`), adopts the new tree and optimises lengths and rates again. The refinement stops when a cycle accepts no move or after `--spr-max-cycles`. The existing final phase follows with the requested indel policy and topology operations
- [x] One objective: scoring, fitting, acceptance and the length fits between cycles use the sequence likelihood alone, with topology operations off. The trace rows of the refinement have objective `sequence`. The requested indel policy comes back for the final phase, its indels counted and its indel rates estimated on the refined tree
- [x] [SPR rounds](../../packages/treetime/src/partition/marginal/sparse/rounds.rs) scan all prunes at the start of each cycle. Later rounds start within two edges of the previous batch and check the remaining prunes if no local move is accepted. By default the search keeps parsimony ties at slack 0 and loosely fits the best three places per prune. It greedily selects compatible moves and halves a batch that falls more than 1e-3 short of the best single gain.
- [x] Consistent start (`fn settle()`): the best evaluated lengths and rates of the current topology are restored and one pass gives the messages and log-likelihood the search uses, also when the iterations stopped at `--max-iter` after changing lengths
- [x] History: after an accepted cycle, `fn TopologyHistory::restart()` starts the history afresh without excluding the next evaluation, so the accepted configuration, with its fitted attachment lengths, can stay the best iteration; unlike `fn topology_changed_after_fit()`
- [x] Partition rates: estimated by the first optimisation, fixed during the rounds of a cycle, updated by the optimisation between cycles; the next settle rebuilds the messages
- [x] Names: nodes a move adds get generated names (`fn adopt()`)
- [x] Zero lengths with indels: a move can leave an edge that carries an indel at length zero, where the indel log-likelihood is $-\infty$. Before the final phase such edges get the initial guess with `ExistingBranchLengths::Keep`, as an input tree's would
- [x] Refused with the dense representation (argument and parameter error) and on a graph of several segment trees or any node with several parents; skipped with a warning at `--max-iter 0`
- [x] Measured through the CLI from branch-length-optimised parsimony trees under `--no-indels`: ebola −37032.82 → −37021.93 (37 s), rsv −248840.47 → −248817.83 (66 s), one thread
- [ ] Parallel search across subtrees
- [ ] Indels in the branch-length fits of the refinement, then possibly in scoring and acceptance
- [ ] A test where partitions of different rates prefer a topology that parsimony scores the same

## GTR Integration

- [x] `--model` and `--model-params` wired through `GtrModel` for all named models and inference
- [ ] Per-iteration GTR refit in standalone `optimize`: [v0 refits with `infer_gtr`](../../packages/legacy/treetime/treetime/treeanc.py#L1307-L1310), while [the v1 loop updates relative rates](../../packages/treetime/src/optimize/run_loop.rs#L323-L331). In `timetree`, [marginal rounds refit inferred models on clock lengths](../../packages/treetime/src/timetree/round.rs#L413-L426)
- [ ] GTR rate optimization (v0: `optimize_gtr_rate()` optimizes overall substitution rate mu)

## Reuse by Timetree

- [x] [`ReconstructionRef::create_edge_contribution()`](../../packages/treetime/src/partition/marginal/reconstruction.rs#L354-L369) dispatches to dense and sparse partitions
- [x] [`EdgeContributions::with_edge()`](../../packages/treetime/src/optimize/gather.rs#L16-L28) gathers contributions from partitions that carry the edge
- [x] `compute_branch_length_distribution()` evaluates log-likelihood (substitution + Poisson indel) on grid, converts to time-domain distribution
- [x] `evaluate_with_indels_log_lh_only()` for grid evaluation without substitution derivatives (matches `optimize_edge_lengths()`'s edge evaluator)

## Branch Length Modes

- [x] Marginal mode (profile-based optimization with full probability vectors)
- [ ] Joint mode (removed in v1, see [kb/decisions/ancestral-joint-reconstruction-removed.md](../decisions/ancestral-joint-reconstruction-removed.md))
- [x] Input mode in `timetree` only: [skip ML branch optimization](../../packages/treetime/src/timetree/pre_loop.rs#L121-L123) and [use Poisson below 0.05 substitutions per site, Gaussian otherwise](../../packages/treetime/src/timetree/inference/input_branch_length.rs#L149-L170)

## Short Branch Handling

- [x] Branch length floor for marginal messages: `1e-3 * one_mutation` ([v0](../../packages/legacy/treetime/treetime/treeanc.py#L758-L760), [dense](../../packages/treetime/src/partition/marginal/dense/partition.rs#L81-L89), [sparse](../../packages/treetime/src/hacks/fix_branch_length.rs#L9-L12)). The [per-edge optimizer](../../packages/treetime/src/optimize/dispatch.rs#L287-L294) can still select zero in both representations. See [Topology Cleanup](#topology-cleanup-v1-only) for pruning

## Current Limitations

- [ ] Automatic choice of the representation with `--representation auto` (the default): `infer_dense()` always returns false, so the default is sparse ([kb/issues/N-representation-infer-dense-stub.md](../issues/N-representation-infer-dense-stub.md))
