# Sparse directional edge messages

**Proposal, December 28, 2026.** Store the evidence on each side of an edge in the same sparse form. Let an unobserved subtree inherit the latent reference and its exact state counts. Propagate the outside profiles down its edges. **No operation on an unobserved interval should have to enumerate its sites, reconstruct a sequence or look up an ancestor for each position.**

**Dependency.** Prototype under [column homology](substitution-likelihood-through-gaps.md). Production adoption is blocked on the gap model decision. If independent insertion origins remain, the same message representation can serve both models. The transition across a component boundary changes.

The [paired SPR results](../reports/2026-12-28-spr-search.md#column-homology-experiment) motivate revisiting the representation. The [sparse layout and arithmetic](sparse-likelihood-layout-and-arithmetic.md) provide the starting point.

## Implementation plan

Start with the existing `TREETIME_SPR_GAPS=missing` experiment. Keep production defaults until step 5.

1. **Separate references and masks.** Build the latent substitution reference through gaps. Retain biological indel histories for output. Check that changing internal gap masks leaves the substitution likelihood unchanged.
2. **[Implement both edge directions](../issues/M-sparse-directional-endpoints.md).** Store two endpoint likelihoods. Use direct products at binary forks and temporary products for guarded division at polytomies. Derive posteriors on demand. Match dense GTR pruning within `1e-9` with folding off, including rerooting inside an unobserved clade.
3. **[Unify shared rows](../issues/M-sparse-directional-inheritance.md).** Use one representation for default and partial tables. Inherit references and exact counts through unobserved ranges. Prepare boundaries once. Verify that longer ranges add no row work or per-site lookups.
4. **[Check SPR and output](../issues/M-sparse-directional-spr.md).** Compare placements with fresh rebuilds. Verify ancestral calls and indel payloads. Repeat filtering experiments on parsimony-built trees.
5. **[Measure scaling](../issues/M-sparse-directional-storage.md) and decide.** Compare uncached endpoints with the current layout. Benchmark retaining propagated child messages at polytomies only and at all forks. Allow a constant memory increase for simpler code if scaling holds. Decide whether to adopt column homology.
6. **If adopted**, migrate reconstruction, optimization and timetrees together. [Resume SPR integration](../issues/M-optimize-spr-sweep.md) with one accepted move, a full rebuild and rollback verification.

## What changes in storage

Both directions already exist. The [edge structs](../../packages/treetime/src/partition/storage/sparse.rs) retain three distributions per edge. The names describe the destination or source, so it helps to distinguish where the rows are evaluated.

| Distribution | Evaluation point | Lifetime today |
| --- | --- | --- |
| `msg_to_parent` | Child endpoint, before crossing the edge | Stored |
| `msg_from_child` | Child evidence propagated to the parent | Stored |
| `msg_to_child` | Parent endpoint, excluding the child, with the prior | Stored |
| `msg_from_parent` | Parent evidence propagated to the child | Temporary |

See the [backward](../../packages/treetime/src/partition/marginal/sparse/backward.rs) and [forward](../../packages/treetime/src/partition/marginal/sparse/forward.rs) passes. Keeping only the two endpoints could save the stored propagated child distribution. The additional cost is carrying outside rows into unobserved subtrees where the current forward layout omits them. A neutral upward factor there says nothing about the information available in the opposite direction. Measure both effects, including any propagated views retained for reuse.

### Workspace at a vertex

The backward pass multiplies propagated child messages to form the child-side endpoint likelihood. In the forward pass each child needs the product excluding its own contribution.

- **Binary fork.** Multiply the incoming parent message by the other child's propagated message and any local evidence. This avoids division. Each sibling factor still needs propagation if it was discarded after the backward pass.
- **Polytomy.** Form the full product once from the stored child-side endpoint at the vertex and the incoming parent message. At the root use local evidence and all child inputs. Divide out each propagated child factor on a common sparse layout, accounting for log scales. Recompute the product excluding that child wherever zeros, small divisors or folding make division unreliable. An identity factor needs no division.

Keep the product free of the equilibrium prior. Release vertex scratch after constructing all outgoing endpoints. If a posterior is requested, multiply the full product by the prior and normalize. After the traversal, recover the same product from any incident edge by multiplying the local endpoint by the opposite endpoint propagated across that edge. This takes one propagation regardless of degree. Cache a posterior only if repeated use justifies it.

## What happens below the last informative node

Suppose the subtree below $v$ has no observations on an interval, but its parent $u$ has evidence there from another direction. On the edge between them the two messages have different content.

- From $v$ towards $u$, the conditional likelihood is one for every state. This direction contributes no information.
- From $u$ towards $v$, the shared profiles describe the evidence outside the subtree. Propagate each occupied row across the edge. Carry its reference state and multiplicity unchanged.

The same rule applies at every subsequent edge inside the unobserved subtree. The profiles broaden with evolutionary distance. The reference letters stay those of $u$, even if the most probable state of a profile changes. No reference substitution occurs on these intervals. At a fork both children can reuse the same incoming rows before propagation through their respective branch lengths.

For example, suppose 10,000 positions share a table with counts $(3000,2000,2000,3000)$ in A, C, G, T order. Crossing five edges requires five applications of a transition matrix to the four rows. The counts remain unchanged.

Now attach a subtree with data only on $[4800,5200)$. Both endpoints were indexed during preparation. Suppose the inherited index returns $(120,75,85,120)$ for these 400 positions. The two flanks together retain $(2880,1925,1915,2880)$ and can still share the old table. If the new input makes two A positions and one G position explicit, the middle table starts with $(118,75,84,120)$ shared sites. Combine those rows and the three exceptions separately. The counts reconcile as $9600+397+3=10000$ before folding. This takes one indexed interval query, a split of the message layout and work for the affected rows and exceptions.

If the source contains several shared tables, propagate each one. Individually represented sites remain explicit until they fold into a shared row. Folding changes how multiplicities are distributed among rows, while the total reference composition stays fixed. If no direction has evidence, the posterior is the equilibrium distribution.

## One convention for both directions

Cut edge $uv$. Let $L_{u\setminus v}(i)$ denote the likelihood of the observations on the $u$ side conditional on state $i$ at $u$. Write $P_{ij}(t)$ for the probability of moving from $i$ to $j$ in the mathematical row convention. Let $e_u$ be the local observation likelihood, with all ones at unobserved nodes.

$$
L_{u\setminus v}(i) = e_u(i)\prod_{w\sim u,\ w\ne v} m_{w\to u}(i),
\qquad
m_{u\to v}(j) = \sum_i P_{ji}(t_{uv}) L_{u\setminus v}(i).
$$

Store the two endpoint likelihoods with their log scales on the edge. A propagated message is the view needed by a neighbor. Compute it from the endpoint rows and current effective branch length. Cache it only where reuse warrants the memory. A branch optimizer can vary the transition without undoing a previous propagation. Invalidate a propagated cache when its source, model, rate or length changes.

Detailed balance permits the same operation in either direction. Include the equilibrium prior once when evaluating a column at an edge,

$$
\mathcal L = \sum_{i,j} \pi_i L_{u\setminus v}(i) P_{ij}(t_{uv}) L_{v\setminus u}(j),
$$

or when deriving a node posterior proportional to $\pi_i e_u(i)\prod_{w\sim u} m_{w\to u}(i)$. Restore the accumulated log scales for an absolute likelihood. The current forward message already includes the prior. Convert that convention explicitly during migration and check with nonuniform frequencies.

For a row $f$ at the last informative node, the conditional likelihood after distance $d$ is $P(d)f$. Its posterior is the normalized product with $\pi$. If starting with a posterior column vector instead, propagate it by $P(d)^\mathsf{T}$. This distinction matters under nonuniform GTR. For a single homogeneous partition, $d$ is the sum of the effective edge lengths after applying the floor on each edge. Sequential propagation already implements this identity. There is no need to store ancestor pointers or accumulated distances in a separate recovery structure.

## Do origins need a separate message type?

No. In the [current backward pass](../../packages/treetime/src/partition/marginal/sparse/backward.rs), `SparseEdgeBackward.origins` is the set of sites missing at the parent but covered at the child. Both passes consult this one set. [`propagate_inherited`](../../packages/treetime/src/partition/marginal/sparse/message.rs) handles the boundary and `origin_log_lh` accounts for the independent component once.

Under column homology on an ordinary tree, evidence below any child implies evidence below its parent. The set difference is therefore empty on every edge, including edges crossing a biological gap. A child without evidence can still receive an informative outside message. That is the opposite coverage pattern and needs only ordinary propagation.

If the independent-origin model is retained, a boundary can be expressed in the same conditional-likelihood arithmetic. Replace the inherited transition on the affected intervals by $K_{ij}=\pi_j$. For an endpoint row $f$ the outgoing row is

$$
(Kf)_i = \sum_j \pi_j f_j
$$

for every receiving state $i$. The normalized message carries no state preference. Keep the scalar in the log scale so the component likelihood is counted exactly once. In the reverse direction the same rule follows from detailed balance. Equivalently, the edge joint weight factorizes as $\pi_i K_{ij}=\pi_i\pi_j$. This is independent of branch length. A single edge boundary mask can select this operation for either direction. No duplicated origin lists or special profile class are needed. This formulation describes a possible compatibility path for the prototype.

## Representation and invariants

| Owner | State |
| --- | --- |
| Node | Local observation, biological gap mask and optional derived posterior |
| Tree and edges | One latent root reference per partition, sparse reference substitutions, branch lengths and separate biological indel histories |
| Edge direction | Conditional likelihood rows, interval layout, explicit exceptions, uninformative ranges and normalization |
| Reference index | Exact counts of canonical reference states for indexed intervals, shared by versions with unchanged content |

**Shared rows.** Give the current fixed and partial tables one representation and one arithmetic path. Each table has a profile and count per canonical reference state. One table is the default over the complement of the other ranges and exceptions. Additional tables may cover disjoint intervals with the same inputs. The default saves boundaries. It carries no special biological meaning.

**Evidence and masking.** An uninformative range is a directional identity factor. Omit it in products and preserve the mask so that later operations know where evidence is absent. A flat numerical profile alone does not establish absence of observations. Keep observed unknowns and biological gaps distinguishable for output. A gapped internal node can carry informative messages in both directions. Apply its biological mask when emitting sequence and histories.

**Reference translation.** Choose a common latent reference for the two endpoint tables on an edge, initially the reference at the child in the storage rooting. Reference states index rows independently of the conditional state over which the profile is defined. At a vertex translate incident references using the sparse substitutions on their edges. Promote affected positions to explicit rows before combining. Keep the reference rooting independent of the root chosen to evaluate the likelihood.

**Reroot into an unobserved clade.** First move the evaluation root to an existing vertex inside the clade, keeping physical edges, lengths and the reference anchor fixed. Address the two endpoint messages by their incident vertices. Along the reversed path the informative direction now points towards the new root. The message from the unobserved side remains the identity. Do not initialize the new root from an invented sequence or replace the incoming evidence by the prior. Combine the incident messages there with the prior once. For a separate storage reroot test, rebuild the reference index once, translate changed labels through the reversed edits, and compare profiles by physical position and direction. A storage reroot is outside the placement loop.

**Exact counts.** Reuse the persistent [count tree](../../packages/treetime/src/partition/marginal/sparse/counts.rs). Build it over latent references and update versions with reference substitutions. Biological indels affect the separate output history. Before walking, collect the union of required boundaries from both sides of the forest, including projected alignment boundaries where applicable. As in [walk preparation](../../packages/treetime/src/partition/marginal/sparse/placement/walk/history.rs), reuse an aligned index or supply missing endpoints as `extra_cuts` to `prepare_index` once per affected partition. This rebuild scans the root sequence and recreates persistent versions. Charge it to preparation. During placement only the message layout can split at indexed boundaries. Reject unaligned queries. If an accepted edit needs new cuts, prepare the next index outside the walk. For every interval, shared counts plus explicit reference counts must reproduce the covered reference composition. Root proportions rescaled to the interval length cannot guarantee this invariant and can bias nonuniform models.

**Combining and folding.** Refine incoming ranges together using the [layout](../../packages/treetime/src/partition/marginal/sparse/layout.rs). Visit the union of explicit sites and reference changes once. Count the remainder per state with indexed range queries. Account for each normalization increment with its pre-fold multiplicity. First share identical tables. Then evaluate merging compatible shared tables under the [existing folding criteria](../decisions/sparse-fold-relative-tolerance.md), comparing every occupied state with the chosen representative. Preserve masks, counts and scales. A comparison at one representative position cannot certify equivalence across different layouts.

## Consequences for SPR

On a virtual cut, replace the contribution from the cut side. At each subsequent vertex form the product excluding the destination, then propagate it along the next edge. Both traversal directions use the same operation. A target with no descendant evidence already has the outside rows needed to score an attachment. If a candidate supplies evidence over part of that domain, split the affected message groups at prepared boundaries. Continue carrying sparse reference edits and biological histories for candidate construction and eventual installation.

An unchanged outgoing message may allow reuse farther along a path. It does not establish that more distant placements are uninteresting. Check coverage, normalized rows on a common layout, reference translation and scale handling before reusing messages. Compare scores and winners against full propagation before enabling an approximate stop.

## Prototype and decision criteria

1. [Endpoint correctness](../issues/M-sparse-directional-endpoints.md). With folding disabled, match dense pruning at every vertex rooting within $10^{-9}$ on small nonuniform GTR fixtures. Include rerooting into an unobserved clade, zero branches, globally unknown columns and internal biological gaps with informative descendants.
2. [Inheritance and counts](../issues/M-sparse-directional-inheritance.md). For one homogeneous generator and rate per row along the path, compare successive propagation with direct propagation over the sum of effective distances. For differing generators use the ordered product. Separate rate classes before sharing rows. Check unchanged counts, the reverse identity and the partial attachment example. Require zero index rebuilds during a walk.
3. [Storage and propagation cost](../issues/M-sparse-directional-storage.md). Compare the current three distributions with two endpoints alone on identical missing-data fits. Require the uncached design to preserve storage and propagation scaling. A constant factor increase in memory can be justified by simpler directional arithmetic or the removal of separate outside recovery logic. Use the controlled doublings in the issue to distinguish these costs from a change in growth rate. Measure selective caching as a separate time and space trade-off. Report rows by kind, retained bytes per edge, peak scratch, total fit memory and runtime for each configuration.
4. [SPR and output agreement](../issues/M-sparse-directional-spr.md). Repeat the paired searches under column homology. Require agreement with full propagation and fresh rebuilds on small fixtures, unchanged emitted sequences and indel histories, and no change in measured work with interval length at fixed layout. Review the gap model decision and storage results before migrating consumers.
