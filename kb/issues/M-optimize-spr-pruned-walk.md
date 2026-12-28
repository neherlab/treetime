# Measure the locality and accuracy of a sparse SPR walk

**Before integration**, resolve the [gap model proposal](../proposals/substitution-likelihood-through-gaps.md). The [paired SPR measurements](../reports/2026-12-28-spr-search.md#column-homology-experiment) show why filter thresholds and predicted gains depend on that choice.

After [placement scoring](M-optimize-spr-placement-score.md), implement the [read-only walk](../proposals/likelihood-spr-refinement.md#the-pruned-walk). Compare fresh products with factor replacement on identical cuts, including large polytomies and near-zero entries. Track the sites where removing a contribution changes coverage. Reconstruct outside evidence on demand. Require the fitted tree and its messages to remain unchanged on rejection and cancellation.

Benchmark against exhaustive search within the same radius. Separate losses from candidate filtering, length initialization and propagation stops. Report work and peak temporary storage by shape, size, missingness and radius, including long tails. Recommend limits only after comparing gain against cost.

## Read-only reference walk

The [test-only implementation](../../packages/treetime/src/partition/marginal/sparse/placement/walk.rs) starts from a fitted ordinary tree. For a non-root binary fork it virtually replaces the two surviving edges with one transition over their summed raw lengths. The original split and pendant lengths define the stay at distance zero. The two directions through the former fork reuse its Fitch reference to translate the messages. This avoids constructing a replacement node or rewriting either edge.

Each further step scores the edge before propagating across it. Towards the root, the descendant product changes. Away from the root, the outside product changes. Fresh products exclude the destination and use the incoming changed message in place of its cached counterpart. Only a root product introduces the prior. Trial scores are relative to the same forest. The interior trial uses the midpoint with the old pendant length.

The traversal holds one incoming sparse message and a neighbor cursor per active path vertex, a reversible map of net substitutions and one reusable vector of changes. Trials stream to the caller. The radius counts edge steps from the stay. No fitted messages are mutable. Rejecting or cancelling a walk discards the stack. The optional reference replay scans sequences for verification only.

The comparison method caches one additional reciprocal of the old incoming factor per active branching vertex. For each outgoing direction it multiplies the old outgoing message, this reciprocal and the changed incoming message using their individual Fitch references. A nonfinite divisor or one at or below machine epsilon selects fresh products for the frame. This threshold is experimental. Replacing a factor cannot undo information lost earlier through folding or numerical underflow.

The binary walk handles unknown ranges in both directions, using fresh products at masked frames. It tracks insertion origins and deletion boundaries separately.

On the binary-cut fixtures both methods matched rebuilt forest budgets within `1e-9` for the stay and ten alternative edges. Tests cover radii zero through three, backtracking through the root, and reuse of the fit after cancellation. On a separate 32-sibling fixture, the outgoing products consumed 1,024 factors with fresh products and 96 with replacement, with agreement within `1e-9`. These counts exclude reference changes, propagation and reciprocal construction. They do not establish a runtime speedup.

Each partition counts frames with outgoing trials and the trials themselves by method. The stay is excluded. A masked frame uses fresh products without attempting replacement. Gained coverage disables reuse locally wherever the cached factors lack rows. Only a rejected reciprocal counts as fallback. Divide fallbacks by attempted replacements (successful plus rejected) and report masked counts separately. The 96-factor comparison is the best case with no fallback. Rescaling one old input row by `1e-30` exercises the reciprocal guard without changing the row's likelihood ratios. All 32 outgoing trials then fall back together. This synthetic check measures the effect of the guard, not the incidence of tiny entries in fitted trees.

## Stage 4: locality measurements

The walk reproduces rebuilds. What was unknown is its cost and its
reach. The [driver](../../packages/treetime/src/partition/marginal/sparse/placement/walk/measure.rs)
measures both on real trees and the
[locality tests](../../packages/treetime/src/partition/marginal/sparse/placement/walk/locality_tests.rs)
certify the counters it reads. The [first results](../reports/2026-12-27-spr-locality.md)
cover ebola/362, rsv/a/1000, mpox/clade-ii/2000 and four dengue trees.

### The driver

A test and not a benchmark: the quantity of interest is a distribution
over prunes with long tails, not the mean of a batch, the fit dominates
any batch setup, and a bench target cannot link test-only code. It runs
under `#[ignore]`, takes its dataset, radii, prune budget, seed, method
and output path from the environment, and writes one JSON line per
prune, radius and method beside a summary of medians and tails.

One fit serves every cut of a run; that reuse is the read-only claim.
Each cut is walked twice, once without the counters for the time and
once with them for the rows, since the row census costs the same order
as the products it inspects. Cuts are a reproducible sample stratified
by clade size in octaves, so sums over the tree can be reweighted from
the sample; a different budget selects a different sample.

### The row census

Every outgoing message is compared with the fitted message it replaces,
in the same reference, and each row is sorted three ways: unchanged
when a counterpart of the same identity holds the same value within the
folding tolerance, **regrouped** when no such counterpart exists but the
other message gives those positions the same profile through a default
or a group of its own, and **changed** otherwise. Rows are counted both
as stored rows and as the positions they represent, since a changed
default can cover many positions and still be one row to recompute.

The separation is not cosmetic. Cutting an all-unknown clade changes no
row and regroups many, because the clade owns partial groups in the fit
that the product has no reason to keep. Three corrections came out of
testing that case: a profile standing for no position is not a row, a
shared row must be compared against the other message's shared row and
not against an explicit one, and geometry that does not match is a
change in both directions.

### What the measurements settled

- **No full-tree term per prune.** Across dengue trees from 100 to
  1,954 tips at a fixed radius, per-prune time and visited edges do not
  grow with the tree. Cost tracks visited edges at a rate flat in the
  radius.
- **Row locality is sharp but dataset-dependent.** Essentially every
  inspected position changes at distance one; beyond distance two the
  share falls to 0.006 on mpox and 0.002 on ebola, while divergent
  dengue still changes 0.82 at distance two. The saving is in not
  recomputing unchanged messages rather than in updating changed rows,
  so stage five should measure a propagation stop before any
  incremental row scheme.
- **Factor replacement rarely runs on these fits.** A frame takes fresh
  products whenever its vertex or any child carries a missing range,
  which covers 98 to 100 percent of frames on real alignments. The
  degree threshold cannot be chosen until the gate is widened or the
  method retired.
- **Radius two is too small on mpox.** Winners kept moving outwards
  through radius six, while ebola saturated at three.

The row census estimates locality. Its representative positions do not
certify equality of whole messages. A propagation stop would reuse the
fitted direction while continuing to visit targets and compose path edits.
See the [stage five calibration](../reports/2026-12-28-spr-search.md)
for the corrected baseline and treatment of ties.

The [column homology experiment](../reports/2026-12-28-spr-search.md#column-homology-experiment)
compares independent insertion origins with gaps treated as missing
throughout the substitution fit. Keep the two sets of slack measurements
separate. The missing-data fit eliminated all connectivity changes on
the sampled winners.

### Still to measure

- Allocation volume and peak RSS per prune, which need the temporary
  jemalloc wrapper rather than the scratch counters.
- Split alignments and codon partitions, which the driver supports and
  these runs did not exercise.
- Synthetic shape controls: ladders, stars and wide polytomies, and the
  separate doubling of alignment length, variable sites, missing runs
  and indel payload.
- Folding disabled, the two 20,000-tip seeds, and the comparison
  against ordinary optimization, which needs the sweep of stage five.
- Visit and memory caps. The walk is bounded by radius and
  cancellation; a first-class cap that reports truncation belongs with
  the filtering of stage five. Coverage confinement is already checked
  against a rebuilt remaining tree by the [prune
  tests](../../packages/treetime/src/partition/marginal/sparse/placement/prune.rs).

## Coverage after a virtual cut

The [prune view](../../packages/treetime/src/partition/marginal/sparse/placement/prune.rs) handles both a suppressed binary fork and a retained multifurcation. At the first surviving parent it replaces the fork by the sibling or omits the detached child. It intersects the surviving children's missing ranges and adds the parent's fixed gaps. It stores replacement masks only at changed nodes and stops at the first unchanged mask. The ordinary tree and its fitted counts remain untouched.

The standalone scorer and the prune view share the search for informative ancestors. On the missing-data fixture the first surviving parent loses evidence, the next ancestor supplies one site and the root supplies three. Both cut shapes reproduce the masks of a separately fitted remaining tree. A separate insertion fixture checks that composing the surviving histories preserves the inserted letters even though the root's coverage stays unchanged.

## Carrying outside evidence down the tree

When a child lacks evidence over a range covered at its parent, the outgoing product excluding the child is the pruned parent posterior on that range. The walk keeps that product, the parent count key and the current substitutions to the detached root for those positions. Descendants share the source and accumulate the intervening branch lengths, applying the sequence floor to each edge. A child can add new ranges with a nearer source.

At a target the scorer propagates each source by $\exp(Qt)$ to the parent end of the split. It scores explicit rows and substitutions once and subtracts their source states from the indexed group counts. Only the optional verification pass expands sites. The walk never searches ancestors during placement. The standalone scorer still searches the independently fitted remaining tree as a reference.

## Losing evidence at a binary cut

On ranges where the surviving sibling is unknown and the detached root has evidence, the fitted message entering the old fork already excludes the entire fork. It supplies the outside distribution at the upper endpoint in the fork's reference. Score the stay through the original upper edge. To descend through the surviving sibling, start with the merged length instead. Where the detached root is also unknown there is no join contribution to recover.

Going up, each frame borrows the pruned coverage of the child it came from. At the first parent this is the surviving sibling's coverage. The product keeps the fitted reference domain and masks missing inputs. When the last informative child disappears the resulting likelihood is constant across states. Its scale cancels between the numerator and denominator. The unchanged outside message still covers those sites, so a split on the upward path can use the ordinary three-way score. On a turn down a side branch, the fresh product includes that outside information and excludes the target branch.

The fixtures include coverage loss at successive ancestors, overlapping unknowns on both sides of the cut and a site observed only in the detached subtree.

## Vertex attachments as endpoint splits

The walk evaluates each internal vertex on the edge that first reaches it. The merged edge covers its two internal endpoints. Going up, try a zero upper segment. Going down, try a zero lower segment for an internal child. Other incident edges need only their own interior trial and any new vertex at the far end. An existing split at the same position already supplies the score. A zero-length leaf edge cannot be collapsed into an internal vertex.

The zero is a physical length. Apply the ordinary transition floor of `0.001 / genome_length` when scoring the exact split that would be installed. The floor can make different representations of a vertex score slightly differently. An endpoint split must carry the endpoint's state and gap mask at the junction, with no events on the zero segment.

During length fitting, use the [optimizer's zero-boundary test](../../packages/treetime/src/optimize/zero_boundary.rs) where applicable. It certifies some single-branch optima. It does not test the derivative of moving the split while holding the sum of the segments fixed. Leave collapse to optimizer cleanup. The [short-branch pass](../../packages/treetime/src/optimize/topology/collapse.rs) uses a separate threshold of `0.1 / genome_length` and checks for state changes.

## Pruning from a polytomy

When at least two children remain, keep the fork, including at the root. The two fitted profiles on the stem already describe the detached and remaining components. For the exact stay, [pair their rows](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs) with the existing multiplicities and join them through the original pendant transition. This avoids introducing an extra floored transition at the original vertex.

Start the outward walk at that vertex. Fresh products omit the detached child and the destination. With safe replacement, multiply the cached outgoing message by the reciprocal of the detached factor. There is no replacement factor at this first frame. Each incident edge contributes an interior trial and its far endpoint if internal. The near endpoint is the stay.

For both root and internal cuts, with full and partial coverage, both methods matched independent rebuilds within `1e-9` for the stay, all seven remaining edge midpoints and the opposite internal vertex. The fixtures check radii zero through two. Cuts that would require suppressing a binary root remain excluded.

## Connecting inserted sequence

SPR uses the sequence score alone. An insertion's Fitch letters define the reference for the subtree's backward likelihood. They do not replace that likelihood with a fixed sequence. Retain both the explicit sites and the shared rows inside the inserted interval.

Across a gap the walk keeps the insertion payload in the path history. When it encounters a second insertion, composing the histories gives the residue differences on the overlap. These sites enter the explicit layout and are subtracted from the reference counts. At the target insertion origin, start the outside distribution with the equilibrium prior. A covered junction connects the two subtrees and removes one independent prior. A gapped junction leaves the independent factor unchanged. There is no event-count or Poisson term.

The stay uses the old fork's gap mask. Endpoint trials use the corresponding surviving endpoint's mask. The interior trial starts with the parent's mask. Move an event to the common stem only if the histories from the parent to both children agree on its direction and full alignment interval. Differences in inserted letters enter the substitution layout. Distinct overlapping events stay on their own branches.

## Deletions and split histories

On a downward step, the parent product can still supply evidence at a deletion when the junction has a residue. Filter recovery ranges by the proposed junction mask for each trial. Discard them on crossing the actual gap, so a later insertion starts an independent component. Approaching the deletion from below, the gapped child never contributed to its parent there. At suppression and each upward deletion, restrict recovery to ranges still missing at the target. Reconnected sequence already receives the merged product. Search upwards for the first informative ancestor per remaining interval, retaining its count key, reference changes and transition distance. The gap blocks all evidence from the cut side, so the fitted posterior there equals the outside distribution.

Suppression can remove a deletion followed by an insertion. Compose the two edge histories and use the surviving child's reference for the upward message. Rebuild the outside product excluding the old fork when the merged edge reconnects components. The [coverage extension](../../packages/treetime/src/partition/marginal/sparse/placement/walk/extension.rs) restores newly informative intervals using indexed counts and refreshes their outside messages from the highest changed ancestor down. Only the stay uses the original fork's mask and two lengths.

The [partition walk](../../packages/treetime/src/partition/marginal/sparse/placement/walk/history.rs) prepares path indexes and alignment layouts once. Two independent events can abut inside a codon partition. It projects alignment event endpoints into each partition and rebuilds a count index only if a required boundary is missing. Trials then use indexed counts throughout. It composes substitutions and indel payloads in alignment coordinates, then projects the net history into each partition. Each member scores the same physical lengths with its own model. Traversal order and endpoint availability must agree before summing. Backtracking restores the old history when opposite indels could change event boundaries. The reference currently repeats alignment composition across members and buffers trial totals. Measure both costs before choosing shared storage.

The [deletion fixtures](../../packages/treetime/src/partition/marginal/sparse/placement/walk/deletion_tests.rs) independently prune each site with fixed surviving gaps. They compare the stay, all edge midpoints and internal endpoints to the walk on one alignment and three interleaved codon partitions. They also compare reassembled suppression letters and substitutions. Cases include overlapping deletions, unknown ranges, a suppressed deletion followed by reinsertion, and a parent regaining evidence.
