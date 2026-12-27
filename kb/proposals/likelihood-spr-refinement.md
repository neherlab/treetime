# Likelihood SPR refinement on the implicit representation

## Goal

Refine a tree, built or given, by subtree prune-and-regraft moves that raise the sequence log-likelihood under a fixed substitution model, summed over partitions, without full node sequences: the root sequence, the Fitch substitutions of the edges and the sparse messages are the whole state. The search is judged by log-likelihood differences between trees under one model. Rate variation between sites enters through partitions, not rate categories.

## Design option for SPR — symmetric directional messages

Consider storing the same quantity on both sides of a cut edge. At each endpoint, store the likelihood of the observations on its side conditional on the state at that endpoint, with its log normalization. Today the forward message carries the equilibrium prior and the backward message does not, so exchanging the two requires reweighting.

For an inherited site under a stationary reversible model, join the two sides across an edge of length $t$ as

$$
\sum_{i,j} \pi_i L_u(i) P_{ij}(t) L_v(j).
$$

Detailed balance makes this expression invariant under exchanging the endpoints. A prune or regraft could then use the same operation regardless of which side contains the root. Apply the prior once per connected component at each site. A side without evidence contributes a neutral factor. A gap separating independent insertions requires separate component priors.

Keep the full likelihood update after ordinary rerooting. Rerooting is infrequent, and the value of symmetry here is simplifying the SPR walk. Use the [rerooting tests](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_reroot.rs) to check both orientations against a full rebuild, including changes in coverage and insertion origins.

## Findings from the retired implementation

The December 15 trials compared optimized trees under the same substitution model. IQ-TREE measured sequence log-likelihood gains of 8.7 on ebola/362, 47.6 on rsv/a/1000, 102.1 on mpox/clade-ii/2000 and 410.5 on sc2/5100 over optimization without SPR. The last two runs reached ten rounds while moves were still being accepted. A parsimony filter with slack one retained nearly all the gain on mpox and sc2, but filtering lost 15 to 20 percent on RSV. The experimental local screen missed candidates.

For a future implementation, compare each predicted gain with the realized change after rebuilding under a fixed model. Include reinsertion at the original position, multiple partitions, polytomies and missing subtrees. The old walk had to restore the outside posterior where a newly attached subtree brought evidence to a previously unobserved site. A gap in a reference sequence alone cannot identify those sites.

The large-tree run at revision `2da9d25ce` on 20,000 samples with seed 1 hit the subtree group count guard during the final branch-length fit. Seed 2 completed. Removing the walk retires that reproducer. The underlying pairing question remains open. Preserve the guards and compare compressed pairs with a per-site expansion before reintroducing topology moves.

## Decisions (maintainer, 2026-12-26)

The original implementation was removed. Reimplement the method on a simplified sparse likelihood representation. The walk was built on the sparse code as it stood; carrying it through the planned simplification of that code costs more than rebuilding it afterwards. The earlier measurements above describe the retired implementation.

1. **Remove the probabilistic SPR machinery whole**: `partition/marginal/sparse/{walk.rs, walk/, attach.rs, regraft_round.rs}`, `optimize/topology/regraft.rs`, the `ProfilePath`/`ProfileFrame` half of `path_states.rs`, and the `--regraft-radius` and `--regraft-slack` surface with its generated schemas, contracts and docs. `PathStates`, `PathSeq`, `NodeSeq` and `count_states` stay: the backward and forward passes use them.
2. **The parsimony SPR of the native builder stays** ([packages/treetime/src/build/spr.rs](../../packages/treetime/src/build/spr.rs)). It searches the MAT under parsimony and shares nothing with the sparse likelihood walk.
3. **The experimental local screen goes with the walk** (`walk/local.rs`, `walk/local/product.rs`). It never reached the CLI and its accuracy is unresolved.
4. **The tracelog drops `phase` and keeps `objective`**: `log_lh`, `log_lh_seq`, `log_lh_indel`, `indel_rate`, `objective`. Without regrafting the phase is constant in every row of every run, while the objective still distinguishes runs with and without `--no-indels`. `OptimizePhase`, `LoopState::phase`, `LoopState::objective_indels()` and `fn regraft_phase()` go with it; `fn final_phase()` stays, since its extra evaluation after a topology change is not regraft-specific.
5. **`test_attach.rs` is deleted whole**, with nothing lifted out of it. Its place is taken by a strengthened rerooting-invariance test, which must be written and passing *before* the deletion commit. Rerooting cuts the tree at an arbitrary edge, so it exercises the same forward/backward consistency that the reattachment identities guarded. Building on `fn test_prop_marginal_sparse_log_lh_root_invariance()` ([ancestral/__tests__/test_marginal_root_invariance_prop.rs](../../packages/treetime/src/ancestral/__tests__/test_marginal_root_invariance_prop.rs)) and `fn test_sparse_reroot_keeps_log_lh()` ([sparse/__tests__/test_reroot.rs](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_reroot.rs)), it adds:
   - the per-edge identity, that `msg_to_parent` against `msg_to_child` reproduces the total at *every* edge and not only at the root cut. This is the pairing of [edge_profiles.rs](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs), so it also puts a standing check on the pairing underflow;
   - node posteriors, not only the total log-likelihood, compared between the carried reconstruction and one rebuilt on the rerooted tree;
   - a reroot at every internal node, rather than one chosen position;
   - gaps, `N`, ambiguity codes and polytomies, which the current property generator excludes, and a reroot followed by its inverse.
6. **Order of work.** Record what the walk established before deleting it; retire the user-facing surface and regenerate the contracts; delete the modules and their tests; then collapse what the walk alone forced, namely `combine_scaled` with `Scale` and `ScaledMessage` back into `combine_messages` (the log scale has no other caller, and neither has `log_softmax_with_log_norm_inplace`), `states_at`, and `state_subs` with `state_indels`. The likelihood cleanup follows against its own proposals, and the reimplementation last.

Removal makes the pairing underflow of item 5 unreachable rather than fixed: `edge_profiles.rs` stays, with its `checked_sub` guards, for the branch-length coefficients and the transition counts.
