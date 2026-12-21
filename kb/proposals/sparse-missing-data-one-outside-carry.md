# Sparse missing data: one carry of the outside posterior

A review of the sparse marginal code on branch `implicit-node-seqs` (2026-12-14) for simplifications in the handling of sites without data. It lists where the same quantity has several representations, proposes one representation, and extracts each actionable item into an issue.

## The quantity

At a site where the subtree of a node has no data, the node's posterior is the posterior of its nearest ancestor with data there, propagated down the path; at a site without data anywhere, it is the equilibrium $\pi$, which propagation leaves unchanged. The child contributes no factor: its backward message is 1 there, and the branch-length objective skips the site.

## Representations before consolidation

The sparse passes originally held this quantity in five places:

| Representation | Where it is made | Where it is read |
|---|---|---|
| `SparseNodeState.globally_missing` (`struct GloballyMissing`): ranges without data at the root, profile $\pi$, the same `Arc` at every node | root step of `SparseBackwardPass::node()`; copied in `SparseForwardPass::edge()` | `posteriors()`, `own_posterior_at()`, `map_seq_sampled()`, `internal_ambiguity()`, `leaf_posterior()`, `sparse_root_state()`, `EdgeSites::accumulate()` |
| explicit carried sites (`child_missing` of `fn compute_msg_to_child()`) | forward pass, from the parent's listed posteriors and the sites under indels | merged into `profile.variable` of an internal node, into `msg_from_parent.variable` of a leaf |
| outside groups (`SparseNodeState.outside`, `fn outside_groups()`) | forward pass, from the parent's outside and partial groups and its shared profiles | `outside_at()`, `posteriors()`, `posterior_sites()`, `leaf_posterior()` |
| single sites filled over the child's no-data range (`fn outside_message()` in `attach.rs`) | the regraft walk, per evaluated edge | `combine_keyed()` |
| the parent posterior read directly (`EdgeSites::parent_posterior()`) | transition counts | transition counts |

`msg_to_child` itself leaves out the child's no-data sites: `compute_msg_to_child()` subtracts them from the counts (`removed`) and skips them in the explicit sites. Every reader that needs the outside posterior there rebuilds it from the parent, each in its own way. Leaves and internal nodes put the carried sites in different places. The forward pass splits the no-data range in three (`missing_everywhere`, `missing_in_child`, `under_indels`) to choose among them.

## Decision and state (2026-12-14)

The maintainer's rule, adopted:

1. The Fitch state of a site without data is the state of the closest ancestor with data, the parsimony solution
2. Its probabilistic state is one profile per possible state, with the counts of each state over the stretch, taken from the parent

**Done.** `SparseNodeState.outside` (`struct Outside`) holds the outside posterior of leaves and internal nodes alike: listed sites and groups, propagated from the parent's posterior over the child's no-data range and keyed by the inherited state. `GloballyMissing`, `SitePosterior` and the split of the no-data range in the forward pass are gone; the columns without data anywhere are a group of $\pi$ at the root ([kb/algo/ancestral.md](../algo/ancestral.md), "Sparse marginal design"). Outputs of sparse `ancestral` and `optimize` on `mpox/clade-ii/500` and `sc2/2844` are byte-identical, at the same time and memory. Of the five representations, two remained: `Outside`, and the per-site fill of `outside_message()` in the regraft walk; the fill became groups on 2026-12-15 (below).

**Where `N` stays.** The Fitch compositions count a site without data as unknown, and `PathStates` reads it so, because the shared counts of the messages are differences of compositions and must leave these sites out. The inherited state is the key of the profile lookup only: the rebuilt sequence of an internal node carries it, and a leaf looks up with its parent's state. Making the inherited state the state everywhere needs compositions that count it, and every shared count of the messages then has to leave out the no-data sites explicitly.

## The outside message of the regraft walk

[Outside message construction](../../packages/treetime/src/partition/marginal/sparse/attach.rs) and the [forward pass](../../packages/treetime/src/partition/marginal/sparse/forward.rs) share `outside_at_missing`. The walk adds the parent's explicit sites and groups over the child's no-data ranges to the forward message. The forward message itself still excludes those ranges.

The [December 15 measurements](../reports/2026-12-15-regraft-walk-sites-without-data-as-ranges.md) predate the current [profile references](../algo/sparse-regraft-walk.md). The walk prepares these once per round. Substitution scoring treats a shared deletion like an unknown run when no descendant has residue evidence. An internal Fitch gap can still have data below it. The [gap and unknown comparison](../reports/sparse-regraft-scoring.md#substitution-profiles-with-gap-and-unknown-ranges-treated-alike) checks both encodings. Accepted moves update the Fitch indels separately.

## Smaller items

- The forward pass now refines the parent and child layouts together. `visit_fixed_pairs` uses checked subtraction and selects the child group at the first range of each refined outside group. The [profile pairing test](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs) compares these counts with an independent expansion at each site.
- `child_no_data` stays on the backward edge message: a topology change that moves a subtree (a hoist, a regraft) changes the no-data ranges of the ancestors on both sides, and `insert_new_node_obs()` sets the observations of the new node only, so the backward pass computes the no-data range itself in every update. Storing it in `SparseNodeObs` would need the same bottom-up refresh after every move
- The internal `non_char` mixes no-data ranges and Fitch-resolved gaps with data below ([kb/algo/ancestral.md](../algo/ancestral.md), "Sparse missing data"). This is the source of the gapped-parent sites, the `exclude` ranges of `group_specs()` and the relabelling by `own_state()`. Dense treats every gap as no data, so the marginal passes could read only the no-data range and leave resolved gaps to the output

Done on 2026-12-14: three copies of "sorted ranges contain a position" (`GloballyMissing::contains()`, `Query::is_missing()`, `sorted_ranges_contain()`) call `range_contains()`, and the state counts of `PathSeq::count_states()` use `add_state_counts()`, shared with `count_states()`.

## Related

- [kb/proposals/sparse-shared-profiles-for-sites-without-data.md](sparse-shared-profiles-for-sites-without-data.md): partial groups and class-keyed profiles
- [kb/reports/2026-12-13-sparse-partial-groups-missing-data.md](../reports/2026-12-13-sparse-partial-groups-missing-data.md): measurements of the partial groups
