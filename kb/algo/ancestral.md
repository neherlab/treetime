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

The backward pass (leaf-to-root) computes partial likelihoods. The forward pass (root-to-leaf) computes "outgroup messages" via cavity/division: each node receives the information from the rest of the tree excluding its own subtree, and combines it with the backward message to produce the marginal posterior.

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

The partition owns the parsimony encoding. It stores the root sequence once, edge substitutions and indels, and node observations (ambiguous states, gaps and unknown ranges). A reference nucleotide indexes a profile. Changing the reference and compensating on incident edges preserves the observations and must preserve the likelihood to folding accuracy. Inference reads this encoding without changing it.

[Fitch model inference](../../packages/treetime/src/partition/fitch/gtr_inference.rs) reads full character counts from each Fitch node. [Conversion to sparse likelihood](../../packages/treetime/src/partition/fitch/partition.rs) drops these counts. Topology edits maintain the history and masks. The next likelihood update validates or rebuilds the canonical count index.

During Fitch construction, `fitch.variable` stores state sets and `fitch.chosen_state` records resolved choices. [Fitch cleanup](../../packages/treetime/src/partition/fitch/passes.rs) clears internal state sets. The marginal passes decide which sites need explicit profiles independently for each message.

The pass state contains the posterior profile at sites with descendant evidence and sparse MAP overrides for shared profiles. A posterior mode can disagree with its reference, especially on a long branch with a single observation. The override affects reported sequences and mutations without changing the parsimony composition.

### Substitution histories at insertions

The [insertion model](../decisions/ancestral-insertion-origins.md) conditions on resolved Fitch indels. A site has one substitution tree per connected component of present residues. Each component starts with equilibrium frequencies at its root. An inserted subtree with likelihood vector $b$ contributes $Z=\sum_i \pi_i b_i$ independently of the insertion branch length. Its posterior at the insertion is $\pi_i b_i/Z$. A gap cuts ancestry even when residues occur below it. An unknown observation supplies no residue evidence.

[Dense pruning](../../packages/treetime/src/partition/marginal/shared/pass.rs) resolves the gap ranges before likelihood evaluation, uses a constant backward row $Z$ and supplies $\pi$ to the inserted child. After reconstruction the shared indel code fills event sequences from the appropriate endpoint. Sparse pruning reads resolved coverage from the partition. It adds $\log Z$ to the backward scale, omits the row at the gapped parent and uses $\pi$ at the child. Fixed and partial profiles contribute with their multiplicities.

The branch objective, transition counts and effective length use positions covered at both endpoints. Insertions contribute to equilibrium root counts in both the initial Fitch estimate and marginal refinement. They contribute no substitution time on the insertion edge. The indel term remains separate. See the [analytic tests](../../packages/treetime/src/partition/marginal/__tests__/test_insertion_origins.rs).

The `non_char` ranges combine gaps and unknowns. [New internal nodes](../../packages/treetime/src/optimize/topology/new_node_obs.rs) inherit parent gaps, add deletions and remove insertions. [Rerooting](../../packages/treetime/src/partition/marginal/sparse/reroot.rs) preserves resolved gaps. New nodes, nodes that lose a hoisted child and regrouped nodes then mark as unknown the remaining sites that are missing at all of their children (`fn unknown_from_children()` in [`partition.rs`](../../packages/treetime/src/partition/marginal/sparse/partition.rs)). Only direct children count because data below an independent insertion say nothing about the states above the gap.

After a [collapse](../../packages/treetime/src/optimize/topology/collapse.rs), sibling merge or reversion hoist, the surviving parent can gain or lose evidence. Each partition follows the edited edges upwards until the combined `non_char` ranges stop changing. A gapless internal node already passes through its children's combined evidence, so collapsing it needs no mask update. Rerooting visits the regrouped nodes in postorder. These operations work directly on intervals. [Replay tests](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_count_cache.rs) compare those masks and the count index with explicit sequences on small trees.

### Sparse marginal design

Most sites on a short branch use the same few profiles as other sites with the same local reference and child factors. A distant mutation can make a column globally variable while leaving it implicit in most messages. For related work on sparse likelihoods see MAPLE (<a id="cite-8"></a>[De Maio et al. 2023](https://doi.org/10.1038/s41588-023-01368-0) [[8](#ref-8)]).

**Node sequences**. A sparse partition stores the Fitch root sequence, the substitutions and indels on each edge and the unknown ranges of each node. Both marginal passes share a graph schedule and a [PathStates](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) reader for one update.

- Each covered site uses its own Fitch residue as the key for shared profiles. A gapped node needs no key at that site. An inserted component uses the letters carried by its insertion.
- When a shared MAP call differs from its Fitch residue, the reader visits the affected ranges. It follows the path towards the root until it finds the most recent edit for each position. Unknown ranges read as unknown and deletions elsewhere read as gaps.
- Readers that need a whole sequence rebuild it on demand (`fn fitch_sequence()` [`packages/treetime/src/partition/marginal/sparse/sequences.rs`](../../packages/treetime/src/partition/marginal/sparse/sequences.rs)), replaying the edge events from the root. An internal node inherits its state where no child has data. A leaf keeps its gaps and restores the unknown symbol over its `unknown` ranges. Applying its ambiguity codes recovers the original observation.

**[Backward pass](../../packages/treetime/src/partition/marginal/sparse/backward.rs)**

- A leaf shares profiles for determined states and lists ambiguous observations with their allowed-state profiles.
- At an internal node, `combine_child_messages` collects Fitch substitutions on child edges and positions explicit in child messages. [CandidateSites](../../packages/treetime/src/partition/marginal/sparse/candidate_sites.rs) merges sorted inputs for one or two children and uses a stable sort at wider nodes. Each position produces one row. A substitution supplies the parent and child letters and takes precedence over an explicit row. Other inherited sites share a letter.
- A child without data contributes a factor of one. Partial groups account for changes of coverage over ranges. A gap in the Fitch sequence alone does not require an explicit likelihood calculation.
- `combine_messages` multiplies the factors. The pass propagates the result with $P(t)^T$ to the parent or includes the prior $\pi$ at a root.

At an insertion, `origin_log_lh` integrates the subtree profile against the equilibrium prior once. It intersects each origin with the sorted partial-group index, counts default spans between groups and excludes explicit positions from shared counts. The upward pass keeps the explicit keys but skips matrix multiplication for origin positions and wholly independent partial groups. A group that also covers inherited positions still needs propagation.

**Message combination and partial groups**

[FitchCounts](../../packages/treetime/src/partition/marginal/sparse/counts.rs) splits the root sequence at the endpoints of missing runs at all nodes. It stores the composition of each interval in a segment tree. A child shares unaffected rows with its parent. Substitutions adjust individual counts. Each deletion subtracts the letters carried by its sequence and each insertion adds its letters. The tree uses the slice intersecting each interval. A run crossing several boundaries stays a single event. A newly unknown interval retains the inherited histogram under the mask. The node total excludes all masked intervals, and partial groups query only covered positions.

Before applying an edge, the builder checks both directions of the gap change. Deletions must cover exactly the gaps gained by the child and insertions must cover exactly the gaps lost. Adjacent events can jointly account for one run. A parent with no descendant evidence after rerooting can still carry a residue under an unknown mask. A deletion from that parent to a gapped child is valid even though both endpoints are masked.

Both passes share the index. The cache snapshots the root and edge observations for exact comparison across updates. Reuse also requires matching canonical state indices, parent links, resolved gaps and coverage. The partition length must match the root length before reuse or construction. Each message sums the intervals in its groups and subtracts the current explicit sites. Forward multiplication reuses the counts from division because propagation preserves the layout.

The [layout builder](../../packages/treetime/src/partition/marginal/sparse/layout.rs) sweeps the sorted endpoints of missing ranges and partial groups. At each endpoint it updates the affected child factors. A missing child contributes the multiplicative identity. Otherwise the child contributes its applicable partial profile or its default profile. Intervals with the same factors share a calculation on small nodes. Grouping has a budget of one entry per distinct (range endpoint, message index) pair (`fn group_specs()`). When the factor lists of the stored groups use it up, the remaining intervals are streamed one at a time, so temporary storage does not grow with the number of distinct masks times the number of children.

For each canonical Fitch residue the layout starts with the covered count, subtracts the explicit candidates and then subtracts each partial count as the group is visited. Group counts already exclude candidates. Checked integer subtraction gives the default multiplicity. At a leaf, only ambiguity sites resolved to a canonical residue consume a canonical count. Forward division uses the child counts. Propagation preserves them, so multiplication reads both the default and the partial counts directly from the propagated message.

For each reference state, the [message combiner](../../packages/treetime/src/partition/marginal/sparse/message.rs) computes the unnormalized default product in log space. When fewer than half the factors differ and all default log entries are finite, it replaces just the changed factors. Otherwise it computes the product directly. Starting every interval from the default avoids accumulating numerical error across intervals.

The likelihood uses each row's own log normalizer weighted by its multiplicity before folding. Zero-count rows contribute nothing. Folding changes only the counts stored for later passes. For example, six default sites, three partial sites and one explicit site can be stored as six default and four partial sites if the explicit profile folds into the partial row. The [folding test](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs) checks the likelihood with three distinct scales. The forward pass preserves the groups of the subtree message for subsequent division. Once the retained groups are indexed, a candidate can fold only into the profile a lookup at its position would return. The [profile comparison](../decisions/sparse-fold-relative-tolerance.md) requires both an absolute log ratio of at most $10^{-3}$ and an absolute probability difference of at most $10^{-12}$. A zero matches only zero. Each folded candidate increments the count of its destination exactly once.

**[Forward pass](../../packages/treetime/src/partition/marginal/sparse/forward.rs)**

- `edge_sites` merges three sorted inputs, the substitutions and the explicit sites on each side. Only child rows contribute at origins. The same table drives division and multiplication. The child label keys each row, with a parent reference for division when the labels differ.
- `compute_msg_to_child` divides the parent posterior by `msg_from_child` and normalizes. It splits groups wherever either factor changes and excludes the child's missing intervals. At an insertion it supplies the equilibrium prior directly and retains the group boundary. Every resulting group uses one subtree table. Division records that table in the factors for multiplication, shares the immutable ranges and passes along the counts. This temporary correspondence expires when the edge is complete. [Edge scoring and transition counting](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs) can therefore visit the forward rows once with their stored multiplicities.
- Propagate `msg_to_child` across the edge with $P(t)$ and combine the temporary `msg_from_parent` with `msg_to_parent`. Propagation shares the immutable ranges and their index. The posterior may fold into its applicable shared profile under the [relative tolerance](../decisions/sparse-fold-relative-tolerance.md).
- At sites without descendant evidence, the normalized posterior equals the incoming parent message. [On-demand lookup](../../packages/treetime/src/partition/marginal/sparse/missing.rs) walks up the partition tree until each requested interval reaches an ancestor with evidence, then propagates that ancestor's profiles over the sum of the effective branch lengths. Globally missing sites take $\pi$. Only tests materialize these profiles. Sampling and ambiguity output use inherited calls. The likelihood passes store only the missing ranges.
- Marginal reconstruction inherits the resolved parent residue in an unknown subtree. `compute_ml_subs_for_nodes` skips positions in either endpoint's `non_char` or the child's no-data range.

### Sparse missing data

The **no-data range** in the marginal passes is the resolved node mask `non_char`. Both passes read the mask from the node or its cached counts. Within the remaining child positions, `origins` marks those absent at the parent. The likelihood of a new component reaches ancestors only through its scalar contribution. Reference labels carried through gaps for indexing have zero multiplicity there.

The [missing-data tests](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_missing_data.rs) compare dense and sparse likelihoods, edge objectives, node likelihoods and leaf posteriors.

### v0 differences

v1 backward pass uses log-space arithmetic with logsumexp normalization (dense `normalize_sites_from_log()`, sparse `softmax_with_log_norm_inplace()` in `Products`), as v0 does. The v1 forward pass divides out the child message in probability space; v0 subtracts its logarithm. Both representations call the first state within `1e-10` of the largest probability (`fn most_likely_state()`, [kb/decisions/posterior-most-likely-state-tie-rule.md](../decisions/posterior-most-likely-state-tie-rule.md)); v0 takes the first exact maximum (`np.argmax()`).

### Key functions

- `SparseBackwardPass::node()` (`#SparseBackwardPass::node`, sparse) and `IndexedBackwardPass::node()` (`#IndexedBackwardPass::node`, dense): compute partial likelihoods via GTR matrix multiplication
- `SparseForwardPass::edge()` (`#SparseForwardPass::edge`, sparse) and `IndexedForwardPass::node()` (`#IndexedForwardPass::node`, dense): compute outgroup messages via cavity/division
- `Layout::visit_groups()` streams the partial groups and returns the default multiplicities.
- `combine_messages()` uses `Products` to evaluate profiles in log space and stores the folded result.
- `propagate_inherited()` (`#propagate_inherited`): GTR matrix-vector product `P(t) * profile`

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

**Inherited calls.** Dense and sparse marginal output follow the same rule. At an unknown site an internal node or imputed tip inherits its parent's resolved call, including a sampled state or gap. An informative descendant starts using its own profile again. Each insertion has its own prior. An entirely unknown column stays unknown. Without imputation a tip retains its input symbols.

**Ambiguity and sampling.** [Copying a sampled parent call](../decisions/ancestral-inherit-unsupported-calls.md) uses the zero-length limit and understates variation on long branches without evidence. Inherited calls copy the displayed ambiguity code. A sampled node has no ambiguity report. Only informed sites consume random draws, so seeded results on incomplete alignments can differ from earlier versions. Explicit probability queries still propagate the ancestral posterior along unobserved branches.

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
| [`packages/treetime/src/partition/marginal/sparse/message.rs`](../../packages/treetime/src/partition/marginal/sparse/message.rs)                                                                                                                                         | `combine_messages()` (`#combine_messages`), `propagate_inherited()` (`#propagate_inherited`) |
| [`packages/treetime/src/seq/mutation.rs`](../../packages/treetime/src/seq/mutation.rs)                                                                                                                                                                                   | Branch mutations by full sequence comparison (`stream_sequence_mutations()`)     |
| [`packages/treetime/src/partition/history/output.rs`](../../packages/treetime/src/partition/history/output.rs)                                                                                                                                     | Fitch and marginal output (`stream_preorder()`)                              |
| [`packages/treetime/src/partition/marginal/sparse/partition.rs`](../../packages/treetime/src/partition/marginal/sparse/partition.rs), [`packages/treetime/src/partition/marginal/dense/partition.rs`](../../packages/treetime/src/partition/marginal/dense/partition.rs) | `edge_subs()` of the sparse and dense partitions                                 |
