# Ancestral Reconstruction Algorithms

## Fitch Parsimony

Maximum parsimony (<a id="cite-1"></a>[Fitch 1971](https://doi.org/10.2307/2412116) [[1](#ref-1)]) reconstructs ancestral character states by minimizing the total number of state changes on the tree. The method makes no assumptions about branch lengths or substitution rates, treating all state transitions as equally costly. It remains widely used for seeding ML optimization with initial ancestral assignments due to its speed, and for compression of sequence data to variable-position-only representations.

v1: `fn fitch_backward()`, `fn fitch_forward()`, and `fn fitch_cleanup()` in [`packages/treetime/src/partition/fitch/passes.rs#L111-L377`](../../packages/treetime/src/partition/fitch/passes.rs#L111-L377), driven per partition by [`packages/treetime/src/ancestral/plan.rs`](../../packages/treetime/src/ancestral/plan.rs).
v0: [`packages/legacy/treetime/treetime/treeanc.py#L575-L686`](../../packages/legacy/treetime/treetime/treeanc.py#L575-L686).

### Algorithm

Two-pass dynamic programming on a rooted tree:

**Backward pass** (postorder, leaves to root): For each internal node, compute the set of possible states S from its children's state sets. If the children's sets intersect, S = intersection (no change needed). If they do not, S = union (at least one change occurred on the branches leading to this node). On a binary tree each union operation increments the parsimony score by one. On a node with three or more children v1 takes the states that the largest number of children hold instead of the union ([kb/decisions/ancestral-fitch-plurality-on-multifurcations.md](../decisions/ancestral-fitch-plurality-on-multifurcations.md)). v1 computes no parsimony score.

**Forward pass** (preorder, root to leaves): Assign definite states top-down. At the root, pick one state from S_root. For each descendant, assign the parent's state if it appears in the child's state set; otherwise pick from the child's set.

### v1 extensions

- Fitch stores state sets at variable positions and uses a full sequence per node during the passes. The sparse marginal partition retains the root sequence and edge edits (see [Sparse node data model](#sparse-node-data-model)).
- Indel handling: insertions and deletions are tracked alongside substitutions. A range where the children disagree about a gap stays variable; the forward pass gives it the state of the parent, and the root keeps its sequence there ([kb/decisions/ancestral-root-variable-indel-resolution.md](../decisions/ancestral-root-variable-indel-resolution.md)).
- `BitSet128` state sets: character state sets are represented as 128-bit bitmasks, enabling O(1) intersection and union via hardware AND/OR instructions.
- Parallel traversal: Rayon runs nodes as their dependencies become available.
- Graphs of segment trees: each partition carries an `Inheritance` (`PartitionFitch::inheritance`), either all edges (a tree, the default) or one segment of the graph's edge scopes ([kb/algo/graph.md](graph.md#edge-scopes)). The passes still scan the whole graph. A node that does not hold the segment returns no output; an internal node combines only the children whose edges carry the segment, takes its message from the one parent edge that carries it, and is a root of the segment when no parent edge does, so a segment may have several roots. `require_one_parent()` replaces the tree check: at most one carrying parent per node, any number of roots. Edges that carry only part of a segment (crossover ranges) are rejected until the passes select parents per site. On the toy reassortment graph each segment gives the same sequences, mutations, and root sequence as a run on its own tree (`test_pipeline_segment_graph.rs`)

### v0 differences

v1 selects the first canonical state in the order of the alphabet (`fn choose_state()` in [`packages/treetime/src/partition/fitch/sub.rs`](../../packages/treetime/src/partition/fitch/sub.rs)) when the root state set has multiple elements. v0 selects a random one (`self.rng.integers`). See [intentional change](../decisions/ancestral-fitch-deterministic-root-state.md). On multifurcations the state sets differ from v0 as well (see [Algorithm](#algorithm)).

### Key functions

- `fitch_backward()` (`#fitch_backward`) and `FitchBackwardPass::node()` (`#FitchBackwardPass::node`): postorder pass computing state sets
- `fitch_forward()` (`#fitch_forward`) and `fitch_forward_node()` (`#fitch_forward_node`): preorder pass resolving ambiguities

### References

- <a id="ref-1"></a>Fitch, Walter M. 1971. "Toward Defining the Course of Evolution: Minimum Change for a Specific Tree Topology." _Systematic Zoology_ 20(4):406-416. https://doi.org/10.2307/2412116 [↩](#cite-1)
- <a id="ref-2"></a>Farris, James S. 1970. "Methods for Computing Wagner Trees." _Systematic Zoology_ 19(1):83-92. https://doi.org/10.2307/2412028
- <a id="ref-3"></a>Felsenstein, Joseph. 1978. "Cases in which Parsimony or Compatibility Methods Will be Positively Misleading." _Systematic Zoology_ 27(4):401-410. https://doi.org/10.2307/2412923

---

## Marginal ML

Maximum likelihood ancestral reconstruction via the Felsenstein pruning algorithm (<a id="cite-4"></a>[Felsenstein 1981](https://doi.org/10.1007/BF01734359) [[4](#ref-4)]), equivalent to the sum-product algorithm (belief propagation) on a tree-structured factor graph (<a id="cite-5"></a>[Pearl 1988](https://doi.org/10.1016/C2009-0-27609-4) [[5](#ref-5)]). Each site is treated independently: the total likelihood is a product over sites.

The algorithm computes partial likelihoods at each node - the probability of observing the data in the node's subtree given each possible ancestral state. For an internal node k with children i and j:

```
w_k(X) = [sum_Y P(X->Y|t_i) * w_i(Y)] * [sum_Z P(X->Z|t_j) * w_j(Z)]
```

where P(X->Y|t) = exp(Q*t) is the transition probability matrix from the GTR substitution model. At leaves, w is 1 for the observed state and 0 elsewhere (or spread across states for ambiguous characters). At the root, the site likelihood is `P(D_s|T) = sum_X pi_X * w_root(X)`.

The backward pass (leaf-to-root) computes partial likelihoods. The forward pass (root-to-leaf) computes "outgroup messages": each node receives the information from the rest of the tree excluding its own subtree, and combines it with the backward message to produce the marginal posterior. Dense divides the parent posterior by the child's message; sparse multiplies the messages from the parent and the other children directly (see [Sparse marginal design](#sparse-marginal-design)).

On a graph of segment trees the dense, discrete, and sparse passes read the partition's `Inheritance` as Fitch does ([v1 extensions](#v1-extensions)): nodes outside the segment return no output, messages travel only along carrying edges, the root step applies at every root of the segment, and the log-likelihood sums over those roots. The sparse representation keeps its sequences relative to one root sequence, so a sparse partition needs a segment with one root. On the H3N2 TreeKnit data (four segments, leaves with up to four parents) each segment's marginal sequences, dense and sparse, equal a run on its own tree with the branch lengths of the merged graph; with each tree's own lengths they differ at a few sites, because a shared edge takes the mean length of its segments ([kb/algo/graph.md](graph.md#merging-trees-by-name)).

> [!IMPORTANT]
> **Investigation required.** Check the reported H3N2 segment comparison and the `mpox/clade-ii/2000` memory figures against runs of the current implementation.

Both passes run on the graph scans of [`packages/treetime-graph/src/schedule_scan.rs`](../../packages/treetime-graph/src/schedule_scan.rs): the backward pass on `GraphSchedule::scan_up`, the forward pass on `GraphSchedule::scan_down`, after `Inheritance::require_one_parent()` checks that every node has at most one parent edge that carries the partition. Each scan takes the per-node inputs by value, gives each node step only its own input and the messages of its children (up) or its parent (down), and returns the per-node outputs. A node runs as soon as its dependencies complete rather than at a per-level barrier, and children are combined in edge order, so results do not depend on the thread count.

### v1 implementations

**Dense** (all positions): `fn indexed_backward()` and `fn indexed_forward()` in [`packages/treetime/src/partition/marginal/shared/pass.rs`](../../packages/treetime/src/partition/marginal/shared/pass.rs) (shared with discrete partitions), partition in [`packages/treetime/src/partition/marginal/dense/partition.rs`](../../packages/treetime/src/partition/marginal/dense/partition.rs). Stores full probability vectors at every alignment position. Selected with `--representation dense`.

**Sparse** (locally shared profiles and explicit exceptions): [`packages/treetime/src/partition/marginal/sparse/`](../../packages/treetime/src/partition/marginal/sparse/) (`backward.rs`, `forward.rs`, `message.rs`). Stores explicit profiles only at positions that vary near each node; see [Sparse marginal design](#sparse-marginal-design). The default representation (`--representation auto` selects it for every input).

v0: [`packages/legacy/treetime/treetime/treeanc.py#L762-L927`](../../packages/legacy/treetime/treetime/treeanc.py#L762-L927).

### Sparse node data model

The [dense and sparse representation decision](../decisions/sequence-representation-dense-sparse.md) explains the distinction between the parsimony reference, probabilistic messages and resolved output. Its [four-tip example](../decisions/sequence-representation-dense-sparse.md#local-variation-on-a-small-tree) shows why a column can be explicit in one message and implicit in another.

Each sparse node has observations (`struct SparseNodeObs`) and a pass state (`struct SparseNodeState`), both in [`packages/treetime/src/partition/storage/sparse.rs`](../../packages/treetime/src/partition/storage/sparse.rs).

The partition owns the parsimony encoding. It stores the root sequence once, edge substitutions and indels, and node observations (composition, ambiguous states, gaps and unknown ranges). A reference nucleotide indexes a profile. Changing the reference and compensating on incident edges preserves the observations and must preserve the likelihood to folding accuracy. Inference reads this encoding without changing it.

During Fitch construction, `fitch.variable` stores state sets and `fitch.chosen_state` records resolved choices. [Fitch cleanup](../../packages/treetime/src/partition/fitch/passes.rs) clears internal state sets. The marginal passes decide which sites need explicit profiles independently for each message.

The pass state contains the posterior profile where the subtree has data, the no-data range of the subtree, and sparse MAP overrides for fixed sites. Posteriors at positions without descendant data are derived on demand from the message of the parent edge (see the forward pass). The profile separates explicit positions, default fixed profiles per reference state and partial groups per coverage pattern. Each new backward pass starts from observations alone. A posterior mode can disagree with its reference, especially on a long branch with a single observation. The override affects reported sequences and mutations without changing the parsimony composition.

`composition` gives the counts of the shared rows of every message: the count of each reference state minus the explicit positions with that state and minus the positions in ranged tables (see [Sparse missing data](#sparse-missing-data)). These counts are the per-character multiplicity weights for branch-length optimization ([`packages/treetime/src/partition/optimize/sparse.rs`](../../packages/treetime/src/partition/optimize/sparse.rs)). `non_char` excludes positions from `edge_effective_length` and from the marginal substitution estimates of an edge.

The `non_char` of an internal node mixes two kinds of positions: positions where its subtree has no data, and gaps that the Fitch indel pass resolves although a child subtree has data there (`fn resolve_indels_backward()` in [`packages/treetime/src/seq/indel.rs`](../../packages/treetime/src/seq/indel.rs) resolves a gap when at least one child is gapped and all others are gapped, unknown, or variable in indels). The marginal passes therefore do not read `non_char` to decide whether a subtree has data; they read the no-data range of [Sparse missing data](#sparse-missing-data).

Non-char (N, gap) differences between parent and child are tracked through `non_char` ranges, not as Fitch substitutions. Applying a child edge's fitch_subs and indels to the parent's composition does not reproduce the child's composition when non-char positions differ. This is by design: Fitch parsimony assigns concrete states at ambiguous positions, and N/gap masking is a separate layer.

### Sparse marginal design

Most sites on a short branch use the same few profiles as other sites with the same local reference and child factors. A distant mutation can make a column globally variable while leaving it implicit in most messages. For related work on sparse likelihoods see MAPLE (<a id="cite-8"></a>[De Maio et al. 2023](https://doi.org/10.1038/s41588-023-01368-0) [[8](#ref-8)]).

**Node sequences**: a sparse partition keeps one sequence, the root's (`fn into_marginal_sparse()`); every other state follows from it, the Fitch substitutions and indels of the edges, and the unknown ranges of the nodes. Three readings of these states serve three purposes:

- The marginal passes read a node's state along its path to the root (`struct PathStates` in [`packages/treetime/src/partition/marginal/sparse/path_states.rs`](../../packages/treetime/src/partition/marginal/sparse/path_states.rs)): the label of a listed site where there is one, and else the root's state with the events of the edges on the path applied, through cumulative state counts of the root sequence per block of 64 sites for counts over ranges. The node's `unknown` ranges read as unknown. A deletion outside those ranges reads as a gap (`PathStates::overrides()`)
- Readers that need a whole sequence rebuild it on demand (`fn fitch_sequence()` [`packages/treetime/src/partition/marginal/sparse/sequences.rs`](../../packages/treetime/src/partition/marginal/sparse/sequences.rs)), replaying the edge events from the root. An internal node carries the state it inherits also where no child has data, which selects its posterior there (see the forward pass); a leaf keeps its gaps and restores the unknown symbol over its `unknown` ranges, so the leaf's input comes back with its ambiguity codes applied. Only the outputs materialize full sequences

**Backward pass** (`fn SparseBackwardPass::node()` in [`packages/treetime/src/partition/marginal/sparse/backward.rs`](../../packages/treetime/src/partition/marginal/sparse/backward.rs)):

- Leaf (`fn leaf_message()`): `fixed` holds the profile of each determined state (canonical and ambiguous) with the leaf composition count of that state. Each ambiguous position becomes an explicit position whose `dis` is the profile of its ambiguity set and whose `state` is the Fitch chosen state (or one member of the set when the chosen state is not canonical)
- Internal node, collection (`fn vertex_product()` in [`packages/treetime/src/partition/marginal/sparse/vertex.rs`](../../packages/treetime/src/partition/marginal/sparse/vertex.rs), shared by both passes): the explicit positions of the node are (1) every gapped-parent site of the node ([Sparse missing data](#sparse-missing-data)), (2) every position with a Fitch substitution on a child edge, with the substitution's reference state as the node state and its query state recorded for that child, and (3) every position explicit in a child message, with the state at the parent end of the child edge (`PathStates::parent_state()`). Child-missing sites go into partial groups (see Partial groups below). Substitutions take precedence. The node state of a position in the node's `non_char` is then the gap (`fn own_state()`)
- Internal node, child states: for each child and each collected position without a substitution on that child's edge, the child state is the child's own Fitch state where it is canonical and the node state otherwise, except in the child's no-data range, where it is gap or unknown. The child state selects the `fixed` vector used when the position is not explicit in that child's message. This is why `combine_messages()` takes a reference state per message rather than per child: the same function serves the forward pass, where the two messages come from the parent and the child
- Candidate site table: both passes record the collection as events in one list (`struct CandidateSiteEvents` in [`packages/treetime/src/partition/marginal/sparse/candidate_sites.rs`](../../packages/treetime/src/partition/marginal/sparse/candidate_sites.rs)). Each event sets the node state or the reference state of one message at a position, either replacing an earlier value or only filling an empty slot, as a map insert or `entry().or_insert()` would. A stable sort by position keeps the recording order within a position, and `finish()` resolves each slot and emits one row per position that has a node state (`struct CandidateSites`)
- `combine_messages()` multiplies the messages. The backward pass propagates the result to the parent edge with $P(t)^T$. At the root it also multiplies in the equilibrium frequencies $\pi$
- Missing data: a gap or unknown reference adds no factor, so a child contributes nothing at its child-missing sites and at gapped-parent sites where it has no data. Child-missing sites that no other event lists form partial groups (see Partial groups below). A gapped-parent site has no canonical node state: it stays explicit, labeled with its most likely state, and leaves the per-state weights unchanged, because `composition` does not count it. The root adds these sites to the tree likelihood in the same way

**Message combination and partial groups**

The [message combiner](../../packages/treetime/src/partition/marginal/sparse/message.rs) sweeps the sorted endpoints of missing ranges and partial groups. At each endpoint it updates the affected child factors. A missing child contributes the multiplicative identity. Otherwise the child contributes its applicable partial profile or its default profile. Intervals with the same factors share a calculation on small nodes. Grouping has a budget of one entry per distinct (range endpoint, message index) pair (`fn group_specs()`). When the factor lists of the stored groups use it up, the remaining intervals are streamed one at a time, so temporary storage does not grow with the number of distinct masks times the number of children.

For each reference state, the combiner computes the unnormalized default product in log space. When fewer than half the factors differ and all default log entries are finite, it replaces just the changed factors. Otherwise it computes the product directly. Starting every interval from the default avoids accumulating numerical error across intervals.

Explicit candidate positions are excluded from the interval counts. Each interval contributes its actual log normalization even when the normalized profile folds into the default. A product can take an output layout: the tables and no-data ranges of the message on the other side of the edge split its groups without entering the product, and groups where that side has no data are kept even if they equal the default. Once the retained groups are indexed, a candidate can fold only into the profile a lookup at its position would return. The [profile comparison](../decisions/sparse-fold-relative-tolerance.md) requires both an absolute log ratio of at most $10^{-3}$ and an absolute probability difference of at most $10^{-9}$. A zero matches only zero. Each folded candidate increments the count of its destination exactly once.

**Forward pass** (`fn SparseForwardPass::node()` and `fn SparseForwardPass::edge()` in [`packages/treetime/src/partition/marginal/sparse/forward.rs`](../../packages/treetime/src/partition/marginal/sparse/forward.rs)). Messages are prior-free and directional, as in the [directional edge messages proposal](../proposals/sparse-directional-edge-messages.md):

- `msg_to_child` (`fn msg_to_child()`) is the conditional likelihood at the parent of the data outside the child's subtree: the product, at the parent, of the message from the grandparent and the messages from the other children, each propagated to the parent. The layout of the product is the child's `msg_to_parent` tables and no-data ranges. Rows where the parent's own state is not a character are relabeled with the child's state
- Polytomies: below four children the product multiplies the other messages directly. From four children (`DIVISION_FROM`) the node computes one product of all messages in log space and divides each child's message out of it by subtracting its logs, so the work is linear in the number of children and no partial product underflows. A zero probability enters a dividing product as a finite `LOG_ZERO`, which division cancels exactly (an approximation documented at `LOG_ZERO` in [message.rs](../../packages/treetime/src/partition/marginal/sparse/message.rs)); dividing out a message of zero likelihood is an error
- Listing invariant (`fn list_child_sites()`): `msg_to_child` lists every site that the child's `msg_to_parent` lists and every Fitch substitution on the edge, taking the row from the shared row of the parent's state, which then stands for one site less. The edge visitor (`fn visit_edge_profiles()` in [edge_profiles.rs](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs)) relies on it and corrects only the counts of the subtree side
- Rows where the parent's subtree has no data (`struct MissingRows`): the parent takes these rows from the message of its own parent edge, with their counts (`MissingRows::within()`), normalizes them with their counts once, and merges them into every message towards a child, so each message keeps the likelihood of these ranges. A root uses rows of ones with the counts of its reference states
- `msg_to_child` is propagated along the edge with $P(t)$ to give `msg_from_parent`. Propagation shares the immutable ranges and their sorted index with the source message. The pass drops the propagated message after computing the posterior. Each edge retains `msg_to_child` and its effective branch length
- The node profile is `combine_messages(msg_from_parent, msg_to_parent)` with the prior. Its explicit positions are the edge substitutions (child state), the explicit positions of `msg_to_child` outside the child's no-data range, and the explicit positions of `msg_to_parent`. Its log-likelihood adds `unobserved_log_lh()`, the rows of `msg_to_child` on the child's no-data range weighted by the prior, which do not depend on the branch length
- Posteriors without descendant data (`struct NodePosterior` in [`packages/treetime/src/partition/storage/sparse.rs`](../../packages/treetime/src/partition/storage/sparse.rs)): at a site where the subtree of a node has no data, the posterior is the parent edge's `msg_to_child` propagated across the edge and multiplied by the prior (`fn posterior_rows()`), computed on demand from the edge message rather than stored. The rows are indexed by the parent's Fitch states through deletions, so under a deletion of the edge the deleted base selects the parent's row. At a root the rows are `pi`. `own_posterior_at()`, `posterior_at()` and `posteriors()` read the stored profile, the derived rows and the shared rows in that order of precedence; sampling, ambiguity codes and attachments read posteriors through them, and transition counts read none at sites without data below the edge ([kb/decisions/gtr-transition-counts-skip-subtrees-without-data.md](../decisions/gtr-transition-counts-skip-subtrees-without-data.md))
- Columns without data in any tip lie in the no-data range of the root. No message lists them; the root's rows of ones with its reference counts carry them down, and their posterior is `pi` at every node
- `fn compute_ml_subs_for_nodes()` places no marginal substitution at a position in the `non_char` of either node or in the child's no-data range

### Sparse missing data

The **no-data range** of a node is the set of positions where its subtree has no data: the gaps and unknown positions of a leaf, and the intersection of the children's no-data ranges at an internal node. The backward pass computes it bottom-up in every update and stores it on the edge to the parent (`SparseEdgeBackward.child_no_data`), so it is never stale after a topology change. Two kinds of sites follow from it:

- **Child-missing site** of an edge: a position in the child's no-data range and outside the parent's `non_char`. The child's subtree has no data there, while the parent has data from other children. The child must contribute nothing at such a site in the backward pass, the forward pass, and the branch-length objective; the shared `fixed` vector of the parent's state would otherwise count it as an unchanged site and pull the branch length toward zero
- **Gapped-parent site** of a node: a position in the node's `non_char` and outside its no-data range, a Fitch-resolved gap with data below. The data of the children with data there must enter the likelihood, although `composition` does not count the site

The dense backend treats gaps and `N` as no data at every node, as v0 does with the `nuc_nogap` alphabet, and is the oracle for both cases: `packages/treetime/src/partition/marginal/sparse/__tests__/test_missing_data.rs` compares the root log-likelihood, the change of every edge objective and of the tree log-likelihood with the branch length, the node log-likelihoods, and the leaf posteriors at `N` sites with dense on cases with `N` and gap runs in leaves and clades, an all-`N` leaf, and gapped ancestors below the root and at the root.

### v0 differences

v1 backward pass uses log-space arithmetic with logsumexp normalization (dense `normalize_sites_from_log()`, sparse `softmax_with_log_norm_inplace()` in `combine_messages()`), as v0 does. The dense v1 forward pass divides out the child message in probability space; v0 subtracts its logarithm. The sparse forward pass multiplies the other messages directly, and at polytomies subtracts the child's logarithm from a log-space product of all messages. Both representations call the first state within `1e-10` of the largest probability (`fn most_likely_state()`, [kb/decisions/posterior-most-likely-state-tie-rule.md](../decisions/posterior-most-likely-state-tie-rule.md)); v0 takes the first exact maximum (`np.argmax()`).

### Key functions

- `SparseBackwardPass::node()` (`#SparseBackwardPass::node`, sparse) and `IndexedBackwardPass::node()` (`#IndexedBackwardPass::node`, dense): compute partial likelihoods via GTR matrix multiplication
- `SparseForwardPass::edge()` (`#SparseForwardPass::edge`, sparse): outgroup messages as direct products at the parent; `IndexedForwardPass::node()` (`#IndexedForwardPass::node`, dense): outgroup messages by division
- `vertex_product()` (`#vertex_product`): collects candidate sites and groups for the messages arriving at a vertex and calls `combine_messages()`
- `combine_messages()` (`#combine_messages`): multiplies or divides operands in log space with logsumexp normalization, to probabilities or log-probabilities, and folds the result
- `propagate_raw()` (`#propagate_raw`): GTR matrix-vector product `P(t) * profile`

### Complexity

Dense pruning takes $O(n k^2 L)$ time for $n$ nodes, $k$ alphabet states and $L$ alignment positions. The sparse passes apply the same transition matrices to explicit profiles and shared rows, with additional work for range groups, counts and reference lookups.

v0 groups identical alignment columns. Sparse v1 shares profiles within individual messages. Its [storage cost](../decisions/sequence-representation-dense-sparse.md#cost-and-intended-regime) depends on local exceptions and coverage patterns, even when every column is polymorphic.

### References

- <a id="ref-4"></a>Felsenstein, Joseph. 1981. "Evolutionary Trees from DNA Sequences: A Maximum Likelihood Approach." _Journal of Molecular Evolution_ 17(6):368-376. https://doi.org/10.1007/BF01734359 [↩](#cite-4)
- <a id="ref-5"></a>Pearl, Judea. 1988. _Probabilistic Reasoning in Intelligent Systems: Networks of Plausible Inference._ Morgan Kaufmann. ISBN 978-0-934613-73-2. https://doi.org/10.1016/C2009-0-27609-4 [↩](#cite-5)
- <a id="ref-6"></a>Kschischang, Frank R., Brendan J. Frey, and Hans-Andrea Loeliger. 2001. "Factor Graphs and the Sum-Product Algorithm." _IEEE Transactions on Information Theory_ 47(2):498-519. https://doi.org/10.1109/18.910572
- <a id="ref-8"></a>De Maio, Nicola, Prabhav Kalaghatgi, Yatish Turakhia, Russell Corbett-Detig, Bui Quang Minh, and Nick Goldman. 2023. "Maximum Likelihood Pandemic-Scale Phylogenetics." _Nature Genetics_ 55(5):746-752. https://doi.org/10.1038/s41588-023-01368-0 [↩](#cite-8)

---

## Joint ML (Unimplemented)

Joint maximum likelihood reconstruction (<a id="cite-7"></a>[Pupko et al. 2000](https://doi.org/10.1093/oxfordjournals.molbev.a026369) [[7](#ref-7)]) finds the single most likely assignment of ancestral states across all nodes simultaneously, rather than marginalizing over alternatives at each node independently. Uses traceback pointers (argmax) instead of marginalization (sum), analogous to the Viterbi algorithm for HMMs vs the forward-backward algorithm.

v1: no joint mode; `--method-anc` offers no joint method. Intentionally removed - see [intentional change](../decisions/ancestral-joint-reconstruction-removed.md).
v0: [`packages/legacy/treetime/treetime/treeanc.py#L934-L1080`](../../packages/legacy/treetime/treetime/treeanc.py#L934-L1080).

See [unimplemented](unimplemented.md#joint-ml) for full v0 algorithm details.

### References

- <a id="ref-7"></a>Pupko, Tal, Itsik Pe'er, Ron Shamir, and Dan Graur. 2000. "A Fast Algorithm for Joint Reconstruction of Ancestral Amino Acid Sequences." _Molecular Biology and Evolution_ 17(6):890-896. https://doi.org/10.1093/oxfordjournals.molbev.a026369 [↩](#cite-7)

---

## Branch Mutations

The `ancestral` and `timetree` commands write the substitutions between the emitted parent and child sequences of every edge, together with the edge's indels. The `optimize` command writes the substitutions of the marginal reconstruction engine instead ([kb/issues/M-optimize-mutations-not-derived-from-emitted-sequences.md](../issues/M-optimize-mutations-not-derived-from-emitted-sequences.md)), and the `prune` command writes the Fitch substitutions of its partition.

v1: `MarginalReconstruction::stream_sequences()` in [`packages/treetime/src/partition/marginal/reconstruction.rs`](../../packages/treetime/src/partition/marginal/reconstruction.rs), called by `AncestralPartition::stream_sequences()` in [`packages/treetime/src/ancestral/partition.rs`](../../packages/treetime/src/ancestral/partition.rs) and, through `fn stream_alignment_sequences()`, by the final step of [`packages/treetime/src/timetree/pipeline.rs`](../../packages/treetime/src/timetree/pipeline.rs).

### Rule

At every position, a substitution is reported when the parent and child states differ and neither is a gap. A substitution into `N` on the edge into a leaf is derived only with `--report-ambiguous`, because no descendant can bridge it. Other substitutions to and from `N` are derived and then resolved by `UnknownMutationFilter` in [`packages/app-output/src/mutation_filter.rs`](../../packages/app-output/src/mutation_filter.rs): unless `--report-ambiguous` is set, it drops them and reports a change across a masked stretch on the edge where the residue is observed again.

Both output paths pack consecutive substitutions into the unknown symbol on leaf edges as `MutationEvent::UnknownRun`. A run stores the first position, the parent letters and the shared unknown symbol. Gaps, unchanged sites and called bases break runs. Split alignments group calls again after mapping them to alignment coordinates. Internal edges retain individual events for bridging unknown ancestors.

Use `MutationEvent::substitutions()` to iterate individual substitutions and `site_mutations()` to include indels. The number of stored events can differ from the number of reported sites. An unknown run contributes zero determined state changes.

### Full sequence comparison

`fn stream_sequence_mutations()` in [`packages/treetime/src/seq/mutation.rs`](../../packages/treetime/src/seq/mutation.rs) materializes every node sequence in preorder, writes it to the sequence sink, and compares each child with its parent over all positions (`fn sequence_subs()`). It serves dense reconstructions and marginal reconstructions with sampled sequences (`--sample-from-profile`).

### Sparse derivation

The [resolved history comparison](../reports/sparse-resolved-history.md) measures agreement with Fitch, inference statistics and release performance.

[Resolved history](../../packages/treetime/src/partition/history.rs) exposes the root sequence and ordered edits on each edge. Fitch supplies its chosen edits directly. Sparse marginal reconstruction uses the substitutions computed in the forward pass and corrects inserted and deleted letters where the calls of the node itself differ from Fitch. The original Fitch events remain available to inference.

[Mutation extraction](../../packages/treetime/src/partition/history/output.rs) reads these substitutions directly. A deletion reports the letters of the reported parent sequence over its range, as the full comparison does. These letters can differ from the stored letters of the edge where the parent copies its state from an ancestor, for example when a reroot leaves a parent without data below a deletion. The `optimize` output (`History::edge_mutations()`) applies the same rule next to the substitutions of the engine. An insertion reports the letters of the child; at a tip without imputation these are its observed symbols. When imputation is disabled, the writer restores the original tip symbols on the emitted sequence. Reporting ambiguous observations can add terminal events without changing the inferred history.

**Inherited calls.** The forward pass places no substitution at a site without data in the child subtree, so the child copies the state of its parent there: the most likely state, a drawn state, or a gap. Sampled sequences follow the same rule (`AncestralPartition::node_sequence()`). Dense reconstruction instead calls the most likely state of the posterior of the node at every site. For an imputed tip with `N` this gives:

- Below a parent base, the tip copies the base
- Below a parent gap, which a column with gaps in some tips and `N` in the others gives, the tip copies the gap; dense calls the most likely state of the posterior
- In a column with `N` in every tip, the root has no data and calls the most likely state of the equilibrium frequencies (`Outside::equilibrium()`), which every node copies; dense gives the same call
- A gap of the input stays a gap in both representations

**Ambiguity codes at inherited calls.** `--ambiguity-threshold` reads the posterior of the node, also at a site where its call is inherited. There the posterior is the posterior of the parent propagated across the edge (`SparseNodeState::outside`); on a long branch it approaches the equilibrium frequencies, and the code can exclude the copied state. On `((A:0.01,B:0.01)X:10,C:0.001)R;` with `ANA` at A and B, `AAA` at C, and F81 with π = (0.02, 0.02, 0.48, 0.48), X, A and B call `A` at the middle site and report `K` (G or T) at threshold 0.05. The inherited calls are at the sites where every descendant tip of the node has `N` or a gap. A root that is also a tip has no parent: its posterior is the root prior restricted to the observed states, for `ARA` with π = (0.2, 0.3, 0.15, 0.35) the probabilities 4/7 for A and 3/7 for G at the middle site, so a threshold above 1/7 reports `R`. Dense and sparse agree on both reports.

**Sequence output.** Both deterministic sparse methods resolve a root and use the same preorder traversal. Each internal node keeps its unmasked sequence until its last participating child takes ownership of the buffer. Split alignments follow the same traversal with one buffer per partition. Only the emitted tip receives the observation overlay. Fitch keeps scratch sequences during the parsimony passes and releases descendant sequences before output. With `--impute-missing-data` Fitch reports the chosen compatible states. Globally unknown columns may stay unknown.

**Mutation-only output.** No descendant sequence is materialized. A requested terminal observation or deletion looks up its parent letters along the path. Combined sequence and mutation output reads these letters directly from the parent buffer. For split alignments the writer translates local calls into alignment coordinates and merges sorted iterators so adjacent unknown calls can share a run across partition boundaries.

**Rust API.** `AlignmentSequences::edge_mutations` and `edge_mutation_counts` follow the reporting flags, including the disjoint-state rule. Without imputation a tip edge reports the observed symbols of the tip, not the inferred states that these symbols mask; with imputation it reports the inferred states.

**Sequence sinks.** `SeqSink::needs_unemitted` defaults to true to preserve existing callbacks. A sink that only needs printed sequences can return false for the relevant track. In particular a FASTA-only request can skip hidden tips while a node-data request can retain them.

The property test `test_prop_sparse_edge_mutations_match_full_sequence_comparison` in [`packages/treetime/src/ancestral/__tests__/test_sparse_mutations_prop.rs`](../../packages/treetime/src/ancestral/__tests__/test_sparse_mutations_prop.rs) checks equality with the full comparison, with and without imputation.

---

## File Index

| File                                                                                                                                                                                                                                                                     | Algorithms                                                                       |
| ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ | -------------------------------------------------------------------------------- |
| [`packages/treetime/src/partition/fitch/passes.rs`](../../packages/treetime/src/partition/fitch/passes.rs)                                                                                                                                                               | Fitch parsimony (backward, forward, cleanup)                                     |
| [`packages/treetime/src/ancestral/plan.rs`](../../packages/treetime/src/ancestral/plan.rs)                                                                                                                                                                             | Method dispatch (`resolve_plan()`), Fitch and marginal reconstruction of all partitions |
| [`packages/treetime/src/ancestral/pipeline.rs`](../../packages/treetime/src/ancestral/pipeline.rs)                                                                                                                                                                       | Ancestral pipeline, results per alignment                                         |
| [`packages/app-commands/src/commands/ancestral/run.rs`](../../packages/app-commands/src/commands/ancestral/run.rs)                                                                                                                                                       | Ancestral command entry point                                                    |
| [`packages/treetime/src/partition/marginal/shared/pass.rs`](../../packages/treetime/src/partition/marginal/shared/pass.rs)                                                                                                                                               | Dense and discrete marginal passes (Felsenstein pruning)                         |
| [`packages/treetime/src/partition/marginal/sparse/backward.rs`](../../packages/treetime/src/partition/marginal/sparse/backward.rs)                                                                                                                                       | Sparse marginal backward pass                                                    |
| [`packages/treetime/src/partition/marginal/sparse/forward.rs`](../../packages/treetime/src/partition/marginal/sparse/forward.rs)                                                                                                                                         | Sparse marginal forward pass                                                     |
| [`packages/treetime/src/partition/marginal/sparse/sequences.rs`](../../packages/treetime/src/partition/marginal/sparse/sequences.rs)                                                                                                                                     | Node sequences rebuilt from the root and the edge events (`fitch_sequence()`)     |
| [`packages/treetime-graph/src/schedule_scan.rs`](../../packages/treetime-graph/src/schedule_scan.rs)                                                                                                                                                                     | Parallel graph scans that run the Fitch and marginal passes                      |
| [`packages/treetime/src/partition/marginal/sparse/message.rs`](../../packages/treetime/src/partition/marginal/sparse/message.rs)                                                                                                                                         | `combine_messages()` (`#combine_messages`), `propagate_raw()` (`#propagate_raw`) |
| [`packages/treetime/src/seq/mutation.rs`](../../packages/treetime/src/seq/mutation.rs)                                                                                                                                                                                   | Branch mutations by full sequence comparison (`stream_sequence_mutations()`)     |
| [`packages/treetime/src/partition/history/output.rs`](../../packages/treetime/src/partition/history/output.rs)                                                                                                                                     | Fitch and marginal output (`stream_preorder()`)                              |
| [`packages/treetime/src/partition/marginal/sparse/partition.rs`](../../packages/treetime/src/partition/marginal/sparse/partition.rs), [`packages/treetime/src/partition/marginal/dense/partition.rs`](../../packages/treetime/src/partition/marginal/dense/partition.rs) | `edge_subs()` of the sparse and dense partitions                                 |
