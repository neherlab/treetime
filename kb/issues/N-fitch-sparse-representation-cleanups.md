# Redundancies and cleanups in the Fitch and sparse parsimony representation

A review of the Fitch backward pass and the sparse parsimony data structures collected the items below. None of them changes results. They are recorded together because they share one cause: the node observation carries derived state alongside the data it is derived from, and each consumer maintains the derived state itself.

Related, already recorded separately: [M-ancestral-fitch-and-optional-node-data-store-full-sequences.md](M-ancestral-fitch-and-optional-node-data-store-full-sequences.md) for `FitchSeqInfo::sequence`, and [N-partition-sequence-state-field-stutters.md](N-partition-sequence-state-field-stutters.md) for the naming of the enclosing field. The `non_char` item below depends on the outcome of [gap and unknown semantics](../proposals/gap-and-unknown-semantics.md), which settles what `gaps` and `unknown` mean and whether they stay stored.

## `non_char` restates `unknown` union `gaps`

`SparseNodeObs`, `FitchSeqInfo` and `DenseSeqInfo` each hold `unknown`, `gaps` and `non_char` [packages/treetime/src/partition/storage/sparse.rs#L26-L32](../../packages/treetime/src/partition/storage/sparse.rs#L26-L32), [packages/treetime/src/partition/storage/sparse.rs#L429-L437](../../packages/treetime/src/partition/storage/sparse.rs#L429-L437), [packages/treetime/src/partition/storage/dense.rs#L59-L65](../../packages/treetime/src/partition/storage/dense.rs#L59-L65). `non_char` is the union of the other two at every assignment found: `observe_seq`, the Fitch forward pass, the dense pass, rerooting, regraft's `rewritten_obs`, and `insert_new_node_obs`.

One site establishes the same value by a different route. `backward_ranges` sets `non_char` to the union of the children's intersected `non_char` with the resolved gaps, while `unknown` is that intersection minus the consensus gaps [packages/treetime/src/partition/fitch/passes.rs#L233-L246](../../packages/treetime/src/partition/fitch/passes.rs#L233-L246). The two agree only because the consensus gaps are a subset of the resolved gaps, which holds for the current indel rules but is stated nowhere.

Either derive `non_char` on demand, or keep it as a cache behind a constructor that computes it, with a debug assertion that the invariant holds. Ten sites currently restate it.

## `variable_indel` and `chosen_state` survive into the sparse representation unread

`FitchSeqDistribution` holds `variable`, `variable_indel` and `chosen_state` [packages/treetime/src/partition/storage/sparse.rs#L486-L493](../../packages/treetime/src/partition/storage/sparse.rs#L486-L493), and `into_marginal_sparse` moves the whole structure into `SparseNodeObs` [packages/treetime/src/partition/fitch/partition.rs#L28-L44](../../packages/treetime/src/partition/fitch/partition.rs#L28-L44).

- `variable_indel` is written by the Fitch backward pass and read by the Fitch forward pass of the same construction. A grep over the workspace finds no reader under `partition/marginal/sparse/`. The dense path clears its own copy after use [packages/treetime/src/partition/marginal/shared/pass.rs#L472](../../packages/treetime/src/partition/marginal/shared/pass.rs#L472); the sparse path does not.
- `chosen_state` is written for every node by the forward pass, and its only reader is `leaf_message` [packages/treetime/src/partition/marginal/sparse/backward.rs#L257](../../packages/treetime/src/partition/marginal/sparse/backward.rs#L257), which iterates `fitch.variable`. `fitch_cleanup` empties `variable` on internal nodes but leaves `chosen_state` [packages/treetime/src/partition/fitch/passes.rs#L370-L376](../../packages/treetime/src/partition/fitch/passes.rs#L370-L376), so every internal node carries a `BTreeMap<usize, AsciiChar>` that nothing reads.

Confirm with the compiler that each is dead on the sparse path, then either clear both in `fitch_cleanup` or keep them out of `SparseNodeObs` altogether. The second is preferable: the type then states what survives construction.

## One field block is restated in three structures

`FitchSeqInfo` is `SparseNodeObs` plus `sequence`, and `into_marginal_sparse` copies the shared fields one by one. `DenseSeqInfo` restates the same interval fields again. A shared observation type, held by each of the three, would remove the field-by-field copy and keep the invariants above in one place.

## The backward Fitch helpers take an edge they never read

`resolve_variable_positions_backward` and `discover_fixed_disagreements_backward` take `&[(&FitchSeqInfo, &SparseEdgeObs)]` and bind the edge to `_` at every use [packages/treetime/src/partition/fitch/sub.rs#L13-L18](../../packages/treetime/src/partition/fitch/sub.rs#L13-L18), [packages/treetime/src/partition/fitch/sub.rs#L76-L84](../../packages/treetime/src/partition/fitch/sub.rs#L76-L84). The pair is built by the caller for them alone [packages/treetime/src/partition/fitch/passes.rs#L172-L184](../../packages/treetime/src/partition/fitch/passes.rs#L172-L184). Both signatures, and the collection in `FitchBackwardPass::node`, can take the sequence information alone.

## `resolve_indels_backward` rescans every child per breakpoint segment

The classification loop iterates over all children for each breakpoint segment [packages/treetime/src/seq/indel.rs#L79-L91](../../packages/treetime/src/seq/indel.rs#L79-L91), and the breakpoints come from the children's own ranges. A node with many children carrying distinct gap boundaries therefore costs about the square of the child count. A sweep over the sorted boundaries, carrying running counts, would be linear in the number of boundaries.

Measure before changing: the cost matters only on wide polytomies with many distinct indel boundaries, which the datasets in `data/` may not contain.

## `composition` is an incrementally maintained cache with no consistency check

`Composition` is updated in place through `add_sub`, `add_indel` and `adjust_count` in the Fitch forward pass, the native builder's Fitch partition, `rewritten_obs` in regraft, and `hoist_reversions`, and recomputed from a rebuilt sequence in rerooting and `insert_new_node_obs`. `adjust_count` saturates at zero [packages/treetime/src/seq/composition.rs#L59-L64](../../packages/treetime/src/seq/composition.rs#L59-L64), so an accounting error loses itself rather than surfacing.

Every new topology edit has to update it correctly, and nothing checks that it still matches the sequence it describes. A debug assertion comparing the stored counts against `Composition::with_seq` of the replayed sequence, run over all nodes in the existing sparse tests, would pin this down cheaply.

## A leaf publishes fixed counts that include its own listed sites

`fitch_forward_node` runs for leaves as well as internal nodes, so `seq.composition = parent.composition.clone()` [packages/treetime/src/partition/fitch/passes.rs#L295](../../packages/treetime/src/partition/fitch/passes.rs#L295) discards the composition that `observe_seq` built from the leaf's own sequence [packages/treetime/src/partition/storage/sparse.rs#L445](../../packages/treetime/src/partition/storage/sparse.rs#L445) and rebuilds it from the parent and the resolved edits. An ambiguous site is counted under its own IUPAC symbol by `observe_seq` and under the committed canonical letter afterwards, while `obs.fitch.variable` keeps listing the position, because `fitch_cleanup` clears `variable` only on internal nodes.

`leaf_message` [packages/treetime/src/partition/marginal/sparse/backward.rs#L275](../../packages/treetime/src/partition/marginal/sparse/backward.rs#L275) then publishes `fixed[state].count` straight from that composition while listing the same sites in `variable`. The rest of the sparse code holds the opposite convention: the fixed counts of a message exclude the sites that the message lists explicitly. `combine_scaled` maintains it by decrementing `kept_counts` for every site it makes explicit [packages/treetime/src/partition/marginal/sparse/message.rs#L225](../../packages/treetime/src/partition/marginal/sparse/message.rs#L225), and `listed_by` relies on it, subtracting from a group only the sites that the other message lists [packages/treetime/src/partition/marginal/sparse/edge_profiles.rs#L134](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs#L134). A leaf message therefore carries each ambiguous site twice, once explicitly and once inside a canonical count.

Nothing reads those counts today. On the subtree side `visit_fixed_pairs` uses only `child.dis`, and the counts that drive the pairing and its `checked_sub` guards come from the outside message [packages/treetime/src/partition/marginal/sparse/edge_profiles.rs#L78](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs#L78); a leaf also has no partial groups, so the loop that could underflow is skipped. `count_transitions` reads counts on the root profile, not on leaves. This is therefore a latent inconsistency and not a cause of the open edge-profile underflow issues.

The two construction paths also disagree, which suggests the current state is unintended rather than deliberate: `SparseNodeObs::new`, used for the node a reroot creates when it splits an edge, goes through `observe_seq` and counts the ambiguity symbol, so a node built that way satisfies the convention while a leaf built through the Fitch passes does not.

Have `leaf_message` subtract its own listed sites from the counts it publishes, so the convention holds whichever composition it is handed. Settling whether a leaf keeps its observed composition at all belongs with the cache question above.

## Validation

- `just lint-rs` and `just test-rs` pass unchanged; these are refactors with no intended behaviour change
- Ancestral and timetree outputs on the `data/` datasets stay byte-identical
- For the dead fields, the removal itself is the evidence: the workspace must compile without them
