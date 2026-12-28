# Timetree Inference

## Initialization

- [x] Load a tree from `--tree`. [Segment trees](../../packages/app-commands/src/commands/timetree/args.rs#L325-L353) require a fixed clock rate and use a [separate marginal loop](../../packages/treetime/src/timetree/segments.rs#L98-L153) without rerooting, tip pruning, a coalescent prior or a relaxed clock
- [x] Date table from `--metadata`, required
- [x] Optional alignment: `--branch-length-mode` `auto` (default) keeps the input branch lengths without an alignment and [requires a positive `--sequence-length`](../../packages/app-commands/src/commands/timetree/settings.rs#L237-L263)
- [x] Several [partitions](representation.md#partitions) share the branch lengths, with one relative rate per partition. With `--partition-rates estimate`, rates are estimated at the end of each ML branch-length pass and refitted on clock lengths in marginal dating rounds (`--partition-rates`, only with two or more partitions and re-estimated branch lengths, [kb/decisions/multi-alignment-partitions.md](../decisions/multi-alignment-partitions.md)); the clock rate of a partition is the clock rate times its rate
- [x] Input branch-length mode takes the saturation level from the site-weighted mean over the partition models
- [x] Missing tip sequences follow the same one-third limit and `--allow-missing-sequences` override as [optimize.md](optimize.md#standalone-command-v1-only)
- [ ] Gap handling matches v0: v0 timetree with the default `--gtr infer` uses the 5-state `nuc` alphabet, where the gap is a state ([packages/legacy/treetime/treetime/wrappers.py#L56](../../packages/legacy/treetime/treetime/wrappers.py#L56)); the v1 nucleotide alphabet puts the gap in the undetermined set together with the unknown character, so a gap carries no state information ([packages/treetime/src/alphabet/alphabet.rs#L129](../../packages/treetime/src/alphabet/alphabet.rs#L129)). In v0, named models `JC69`, `F81` and `TN93` also use the 5-state alphabet, `K80`, `HKY85` and `T92` the 4-state one ([kb/issues/M-timetree-gap-state-v0-divergence.md](../issues/M-timetree-gap-state-v0-divergence.md))
- [x] Initial clock fit uses root-to-node divergences from the starting branch lengths
- [x] Date assignment fails when no valid dates or fewer than three leaves have valid dates
- [x] ML branch-length optimization pre-step in marginal mode (v0: `optimize_tree(max_iter=1)` before and after rerooting)
- [x] Short-branch collapse in the pre-loop (v0 `prune_short_branches()`): after each ML branch-length step in marginal mode, or once before the pre-loop reroot on a marginal reconstruction in input mode with an alignment; see [optimize.md](optimize.md#topology-cleanup-v1-only) for `fn collapse_short_internal_edges()`; a node with a date constraint stays (v0 removes it: [kb/v0-errata/timetree-short-branch-pruning-drops-dated-internal-node.md](../v0-errata/timetree-short-branch-pruning-drops-dated-internal-node.md)); the removed length moves to the child edges, which v0 drops ([kb/decisions/timetree-short-branch-collapse-keeps-the-collapsed-length.md](../decisions/timetree-short-branch-collapse-keeps-the-collapsed-length.md)); the collapse lowers the coverage of the date intervals ([kb/issues/M-timetree-short-branch-collapse-lowers-date-interval-coverage.md](../issues/M-timetree-short-branch-collapse-lowers-date-interval-coverage.md)); `--no-collapse-short-branches` turns it off, as in `optimize`; in simulations at low and medium temporal signal, collapse improved date accuracy on FastTree topologies and reduced it on true topologies
- [x] Tree inference from alignment: v0 calls IQ-TREE, FastTree, or RAxML as subprocesses whenever `--tree` is missing; v1 builds the tree in process with `--build-tree` (`--tree-builder` `native-parsimony`, `native-nj`, `cmaple`, `iqtree`, `fasttree`, `raxml-ng`, `raxml8`, `veryfasttree`), also in `ancestral`, `homoplasy`, `optimize`, and as `treetime build`

## Time Distribution Propagation

- [x] Backward pass (leaf dates to root via convolution)
- [x] Forward pass (root to leaves, refine distributions)
  - [x] Refines every node whose date is not exact, leaves included (uncertain, ranged, and missing dates)
  - [x] Leaves a node given an exact date at that date, unrefined and unclamped
  - [x] Keeps a given date the rest of the tree contradicts, rather than leaving the node undated
  - [x] [Divides out the child message](../../packages/treetime/src/timetree/inference/forward_pass.rs#L476-L495) when present before convolving the parent distribution with the branch distribution
- [x] Backward pass lifts the fixed input date constraint back into the time distribution each round
- [x] The backward pass excludes messages from bad branches (outliers, dateless leaves). The forward pass can still infer their dates
- [x] `--prune-filtered-tips` (off by default): removes the tips that the clock filter flags before the time inference; the tips of `--keep-tips` and `--keep-tips-file` stay in the tree, flagged, as with augur `--keep-ids`. The run finds the flagged tips with the steps up to the clock filter, then infers the time tree on the tree without the removed tips and runs no second filter
- [x] `--prune-undated-tips` (off by default): removes the tips without a usable date before the time inference, except the tips of `--keep-tips` and `--keep-tips-file`. With `--prune-filtered-tips`, the run removes both undated and flagged tips except those explicitly kept
- [x] Build branch distributions from partitions in marginal mode
- [x] Build branch distributions from input lengths in [input mode](optimize.md#branch-length-modes), with or without an alignment (v0 `BranchLenInterpolator` input mode); the first Poisson cell follows v0's cost exactly, the other cells interpolate it within a stated bound ([kb/decisions/timetree-input-branch-likelihood-first-cell-and-bounds.md](../decisions/timetree-input-branch-likelihood-first-cell-and-bounds.md))
- [x] Optional coalescent contribution calculation

## Branch-Length Modes

- [x] `auto` (default, v0 `fn _set_branch_length_mode()`): `input` without an alignment or when the longest input branch is above 0.1 substitutions per site, otherwise `marginal` (v0 chooses `joint`, which v1 does not implement); `marginal` when no input branch has a length. Resolved after the tree is read ([packages/app-commands/src/commands/timetree/branch_length_mode.rs](../../packages/app-commands/src/commands/timetree/branch_length_mode.rs))
- [x] `input` (use tree branch lengths; with an alignment, [fit partitions for saturation](../../packages/treetime/src/timetree/inference/input_branch_length.rs#L60-L85) and use the reconstruction for short-branch collapse, without refitting models during dating)
- [x] `marginal` (optimize via marginal reconstruction)
  - [x] Dense marginal partition branch
  - [x] Sparse marginal partition branch (compresses sequences first)
  - [x] GTR model selection from `--model` flag (named models and inference)
- [ ] `joint` (v0 supports joint optimization)

## Time Marginal Modes

v1 has no `--time-marginal`: every round runs marginal time inference ([kb/decisions/timetree-marginal-only-time-inference.md](../decisions/timetree-marginal-only-time-inference.md)), and `--confidence` is the only switch for date intervals.

- [/] v0 `never`: both versions omit intervals by default; v0 uses joint most-likely times, which v1 does not implement
- [/] v0 `only-final` and `confidence-only`: [v0 adds a marginal pass after joint rounds](../../packages/legacy/treetime/treetime/treetime.py#L390-L395). In v1, `--confidence` requests intervals from the final marginal pass
  - [x] Final timetree pass after the loop [with or without `--confidence`](../../packages/treetime/src/timetree/pipeline.rs#L641-L662)
  - [x] [Final marginal reconstruction](../../packages/treetime/src/timetree/round.rs#L88-L100) on undamped clock lengths in marginal branch-length mode ([kb/decisions/timetree-final-reconstruction-on-the-written-dates.md](../decisions/timetree-final-reconstruction-on-the-written-dates.md))
  - [x] Confidence interval extraction from node time distributions
  - [x] Lower and upper bounds in the node dates table (`dates`)
- [/] v0 `always`: v1 uses marginal times in every round but also runs the final pass ([v0 mode selection](../../packages/legacy/treetime/treetime/treetime.py#L221))

## Coalescent Models

See [coalescent.md](coalescent.md) for the models, lineage counts, merger rates, confidence bands and the missing empirical skyline and point-time counts. The accuracy of the integration over expected lineage counts remains open ([kb/issues/N-coalescent-skyline-quadrature-contract-undecided.md](../issues/N-coalescent-skyline-quadrature-contract-undecided.md)).

- [x] Fixed `--coalescent <TC>`: [rescale a value in substitutions per site after the final clock fit](../../packages/treetime/src/timetree/pipeline.rs#L145-L149) as well as at the start of each round
- [x] Fit `--coalescent opt` and `--coalescent skyline` [before the loop](../../packages/treetime/src/timetree/init.rs#L127-L143) and [at the start of every round](../../packages/treetime/src/timetree/refinement_loop.rs#L99-L116). The initial pass uses the prior, unlike v0 ([kb/issues/M-timetree-initial-round-applies-coalescent-prior.md](../issues/M-timetree-initial-round-applies-coalescent-prior.md))
- [ ] Fit the skyline only in the last round and suppress early convergence as in v0 ([packages/legacy/treetime/treetime/treetime.py#L312-L316](../../packages/legacy/treetime/treetime/treetime.py#L312-L316), [packages/legacy/treetime/treetime/treetime.py#L374](../../packages/legacy/treetime/treetime/treetime.py#L374)). v1 can stop early and uses the last fit for the final pass ([kb/issues/M-timetree-skyline-timing-v0-divergence.md](../issues/M-timetree-skyline-timing-v0-divergence.md))
- [x] Coalescent leaf, internal-node, and root contributions
- [x] [Combine child messages before applying the node prior and date constraint](../../packages/treetime/src/timetree/inference/backward_pass.rs#L114-L129)

## Polytomy Resolution

- [x] Find polytomy nodes with more than two children
- [x] Stochastic coalescent-with-mutations resolution (v0's `--stochastic-resolve`, the only method in v1; [kb/decisions/timetree-stochastic-polytomy-resolution.md](../decisions/timetree-stochastic-polytomy-resolution.md))
- [x] Exact per-branch substitution counts from [`edge_sub_count()`](../../packages/treetime/src/timetree/optimization/polytomy/resolve.rs#L198-L222) in marginal mode, falling back to `round(mutation_length * L)`
- [x] Per-branch coalescent merger rate from the round's coalescent model; when no coalescent prior is requested the model is built from a constant $T_c$ estimated from the tree, replacing v0's per-polytomy window-calibrated dummy rate ([kb/decisions/timetree-frozen-lineage-counts-for-coalescent-prior.md](../decisions/timetree-frozen-lineage-counts-for-coalescent-prior.md))
- [x] Exact hazard integration across lineage arrivals and piecewise-constant merger-rate breakpoints
- [x] Finite input, rate, event-plan, and parent-bound validation before graph mutation
- [x] `--seed` for reproducible resolution; a generated seed is logged when none is given
- [x] Remove undated single-child nodes after resolution; a dated single-child node stays with its date constraint (v0 removes it: [kb/v0-errata/timetree-polytomy-cleanup-drops-dated-single-child-node.md](../v0-errata/timetree-polytomy-cleanup-drops-dated-single-child-node.md))
- [x] Reconcile partition topology after tree change
- [x] Resolution by default as in v0; `--keep-polytomies` turns it off
- [ ] Greedy pairwise merging (v0's `--greedy-resolve`; v1 does not provide this method, and v0 deprecates it as unsuitable for large polytomies)

## Relaxed Clock

- [x] Postorder penalty coefficients (k1, k2)
- [x] Preorder optimal gamma (rate multiplier per branch)
- [x] Coupling parameter (parent-offspring rate correlation)
- [x] Slack parameter (rate deviation penalty)
- [x] [Skip the relaxed clock when `--relax` is absent](../../packages/treetime/src/timetree/round.rs#L108-L125)
- [x] Fit each rate against the duration between the inferred node dates times the clock rate (v0 `clock_length`)
- [x] Keep the fitted rate multiplier of every edge that polytomy resolution keeps; a merged edge keeps the child rate and other new edges start at 1.0
- [x] `--relax` takes finite, non-negative values for slack and coupling. It requires at least one refinement round (`--max-iter` above zero)

## Refinement Iteration Loop

- [x] Loop stops on convergence or `--max-iter`
- [x] Convergence check uses max node-time change below `NODE_TIME_TOLERANCE_YEARS` and `n_resolved == 0`, falling back to `n_diff` when no times are comparable ([kb/decisions/timetree-convergence-on-node-times.md](../decisions/timetree-convergence-on-node-times.md))
- [x] Clock-constrained branch lengths committed with damping 0.5 in refinement rounds and without damping at initialization and in the final pass ([kb/decisions/timetree-clock-constrained-profile-propagation.md](../decisions/timetree-clock-constrained-profile-propagation.md))
- [x] Coalescent lineage counts for the prior stay fixed on one topology. [Refresh them after a topology change and evaluate the trace likelihood against each round's posteriors](../../packages/treetime/src/timetree/refinement_loop.rs#L57-L67)
- [x] [After a topology change](../../packages/treetime/src/timetree/round.rs#L173-L202), reconcile partitions and rate multipliers and [rebuild the prior for the new topology](../../packages/treetime/src/timetree/round.rs#L53-L59) when active
- [x] [With or without a topology change](../../packages/treetime/src/timetree/round.rs#L222-L263), update the marginal reconstruction and models in marginal mode, then infer times with the active prior, if any
- [x] Refit the clock model without rerooting after every iteration, keeping a supplied rate fixed

## Convergence Tracking

- [x] Node-time movement per round (`max_time_change`, `rms_time_change`) - new in v1
- [x] Nodes that gain or lose a date per round (`n_date_presence_changes`) - new in v1
- [x] Sequence change count (n_diff)
- [x] Number of new merger nodes (n_resolved)
- [x] Sequence log-likelihood (`log_lh_seq`, marginal branch-length mode only)
- [x] Node-time log marginal likelihood (`log_lh_time`): [log mass at the roots plus the coalescent normalization](../../packages/treetime/src/timetree/inference/result.rs#L16-L28), like v0's marginal-mode `positional_LH` (the integral of the root's marginal distribution); v0's joint-mode `positional_LH` sums branch-length likelihoods at the inferred lengths and adds the root sequence likelihood when available; v1 has no joint equivalent
- [x] `--output-tracelog`: [one row of metrics per refinement round](../../packages/app-output/src/timetree_trace.rs#L25-L29), TSV or CSV by extension. The [default filename](../../packages/app-output/src/output_plan.rs#L736) is `timetree.tracelog.tsv` when selected
- [ ] Iteration number and modes in the trace as in [v0](../../packages/legacy/treetime/treetime/treetime.py#L1160-L1173)
- [x] Expected coalescent log-likelihood in metrics (`log_lh_coal`, with a prior)
- [x] Typed aggregate likelihood components (`LogLh`) with numeric table serialization

## Confidence Intervals

- [x] 90% maximum posterior region from marginal posteriors (`max_posterior_region()`)
- [x] `combine_in_quadrature()` quadrature sum
- [x] Inverse CDF of the posterior grid for regions with the peak on a boundary
- [x] Rate susceptibility analysis (`compute_rate_susceptibility()`)
- [x] `date_uncertainty_due_to_rate()` via probit function (erfinv)
- [x] Rate susceptibility activated via `--confidence`, with `--clock-std-dev` or the Gaussian rate standard deviation of an estimated rate (v0: `--clock-std-dev` or `--covariation`; see [kb/decisions/clock-ordinary-least-squares-regression.md](../decisions/clock-ordinary-least-squares-regression.md))
- [x] Clock rate stepped toward the maximum of the marginal likelihood of the node times in each refinement round when a coalescent prior is active and the clock rate is not fixed - new in v1, see [kb/decisions/timetree-clock-rate-by-marginal-likelihood.md](../decisions/timetree-clock-rate-by-marginal-likelihood.md)
- [x] Reroot method and tip/MRCA selection passed into clock rerooting
- [x] `--reroot=midpoint` (middle of the longest tip-to-tip path, as `augur refine --root mid_point`; new in v1)
- [x] Date-free methods (min-dev, `--outgroup`, midpoint) root once, before the first clock fit, and keep both clock refits of the pre-loop ([kb/decisions/reroot-date-free-methods-root-once.md](../decisions/reroot-date-free-methods-root-once.md))

## Output

- [x] Timetree Newick
- [x] Timetree Nexus
- [x] Tree-format topology ordering
- [x] Clock model JSON with `timetree.*` basename
- [x] Model document with an alignment (`--output-model`): the unit of branch length (`substitutions-per-site`), the clock rate of the run and whether the clock was relaxed, the alignment files with their number, path, sites and optional indel rate, and one model entry per partition with its number, name, alignment number, sites, site ranges and state characters; also in `--branch-length-mode input`, with the models of its saturation fit ([kb/decisions/model-document-reuse.md](../decisions/model-document-reuse.md))
- [x] Substitution model fitted again in each marginal refinement round (W and π of `infer` partitions, relative rates with `--partition-rates estimate`) on the clock branch lengths of the round - new in v1, see [kb/decisions/timetree-model-update-in-each-round.md](../decisions/timetree-model-update-in-each-round.md)
- [x] Per-file sequence outputs for several alignments follow [io.md](io.md#output-formats)
- [x] Clock regression table (`--output-rtt`, opt-in; one row per sample with the input date, root-to-tip distance and clock-filter flag the final clock model was fitted on; new in v1, v0 has no table; app runs request it for the root-to-tip plot)
- [x] Coalescent time scale and effective population size per segment: `--output-coalescent` (TSV or CSV by extension, `timetree.coalescent.tsv` by default with `--output-all` and a prior) and `--output-coalescent-json` (opt-in). [Fixed time scales have no band](../../packages/treetime/src/timetree/coalescent_timescale.rs#L46-L55); `opt` and `skyline` include bands
- [ ] Root sequence sampled from its posterior in every reconstruction, as v0 does; v1 takes the most likely state ([kb/issues/M-timetree-root-sequence-not-sampled.md](../issues/M-timetree-root-sequence-not-sampled.md))
- [x] Ancestral sequences FASTA (`--output-sequences`, [only in marginal branch-length mode](../../packages/app-commands/src/commands/timetree/args.rs#L476-L479), default under `--output-all` in that mode; reuses the `ancestral` marginal reconstruction, internal nodes always, tips with `--include-leaves`)
- [ ] Branch mutations table ([kb/issues/M-timetree-branch-mutations-output-unimplemented.md](../issues/M-timetree-branch-mutations-output-unimplemented.md))
- [ ] Molecular clock text output or approved replacement ([kb/issues/M-timetree-molecular-clock-text-output-undecided.md](../issues/M-timetree-molecular-clock-text-output-undecided.md))
- [ ] v0 sequence-evolution model text output ([kb/issues/M-timetree-v0-sequence-evolution-model-text-output-missing.md](../issues/M-timetree-v0-sequence-evolution-model-text-output-missing.md))
- [x] Node dates TSV (`--output-dates`, `timetree.dates.tsv`, in the default set; the columns and header of v0 `dates.tsv`, with the bounds of the 90% region with `--confidence`)
- [ ] Substitution rates TSV (v0 writes `substitution_rates.tsv` when `--relax` is used)
- [/] Auspice v2 JSON (schema-valid substitutions, dates, divergence, outlier state, sequences, and genome annotations; no Augur golden master checks the document: [kb/issues/N-io-auspice-output-missing-augur-golden-master.md](../issues/N-io-auspice-output-missing-augur-golden-master.md))
- [ ] Separate outliers TSV ([io.md](io.md#output-formats))
- [ ] Skyline plot and timetree plotting (`--plot-tree`, `--plot-rtt`, `--tip-labels`, `--no-tip-labels` - no flags until the plots exist - [kb/issues/M-timetree-plot-unimplemented.md](../issues/M-timetree-plot-unimplemented.md))

## CLI Options

- [x] `--clock-rate` and `--clock-std-dev` take positive finite values. The standard deviation applies only with `--confidence`
- [x] `--confidence` (90% date intervals; includes rate uncertainty when available)
- [ ] `--covariation`, `--tip-slack`: removed in v1 ([kb/decisions/clock-ordinary-least-squares-regression.md](../decisions/clock-ordinary-least-squares-regression.md))
- [x] `--reroot` / `--outgroup` / `--keep-root`
- [x] `--model` (model selection: named models and inference)
- [x] `--model-params` (`key=value` parameters of a named model, as v0 `--gtr-params`; an unknown key or a malformed item is an error)
- [x] `--zero-based` (mutation positions in the comments of Newick and Nexus trees)
- [x] `--include-leaves` / `--impute-missing-data` / `--reconstruct-tip-states` (drive the reconstructed FASTA: emit tips, impute ambiguous tip states, alias enabling both; see [kb/decisions/ancestral-marginal-tip-reconstruction-and-imputation.md](../decisions/ancestral-marginal-tip-reconstruction-and-imputation.md))
- [x] `--report-ambiguous` (keep mutations from or to `N`/`X` in written mutation lists; omitted by default, as in v0; see [kb/decisions/ancestral-marginal-tip-reconstruction-and-imputation.md](../decisions/ancestral-marginal-tip-reconstruction-and-imputation.md))
- [x] `--seed` (see [kb/decisions/cli-seed-on-commands-with-random-steps.md](../decisions/cli-seed-on-commands-with-random-steps.md))
- [x] `--gen-per-year` (positive finite generations per year, default 50.0, only with `--coalescent`; reports effective population size `N_e = Tc * gen_per_year` to the log for the constant, opt, and skyline modes, and to the coalescent output files above)
- [x] Alignment input `--alignment` (v0 `--aln`)
- [x] TreeTime 0.x spellings: a command line without a command runs `timetree`, the 0.x flags with an unchanged meaning (`--aln`, `--dates`, `--name-column`, `--gtr`, `--gtr-params`, `--rng-seed`, `--outdir`, `--aa`, `--keep-overhangs`, `--verbose <N>`, the 0.x `--reroot` and `--coalescent` values) run as their TreeTime 1 flags, and [other 0.x flags](../../packages/app-cli/src/cli/v0_args.rs#L110-L127) can be ignored, rejected with a replacement, or reported as unavailable
