# Sparse missing data: one carry of the outside posterior

A review of the sparse marginal code on branch `implicit-node-seqs` (2026-12-14) for simplifications in the handling of sites without data. It lists where the same quantity has several representations, proposes one representation, and extracts each actionable item into an issue.

## The quantity

At a site where the subtree of a node has no data, the node's posterior is the posterior of its nearest ancestor with data there, propagated down the path; at a site without data anywhere, it is the equilibrium $\pi$, which propagation leaves unchanged. The child contributes no factor: its backward message is 1 there, and the branch-length objective skips the site.

## Representations in the code

The sparse passes hold this quantity in five places:

| Representation | Where it is made | Where it is read |
|---|---|---|
| `SparseNodeState.globally_missing` (`struct GloballyMissing`): ranges without data at the root, profile $\pi$, the same `Arc` at every node | root step of `SparseBackwardPass::node()`; copied in `SparseForwardPass::edge()` | `posteriors()`, `own_posterior_at()`, `map_seq_sampled()`, `internal_ambiguity()`, `leaf_posterior()`, `sparse_root_state()`, `EdgeSites::accumulate()` |
| explicit carried sites (`child_missing` of `fn compute_msg_to_child()`) | forward pass, from the parent's listed posteriors and the sites under indels | merged into `profile.variable` of an internal node, into `msg_from_parent.variable` of a leaf |
| outside groups (`SparseNodeState.outside`, `fn outside_groups()`) | forward pass, from the parent's outside and partial groups and its shared profiles | `outside_at()`, `posteriors()`, `posterior_sites()`, `leaf_posterior()` |
| single sites filled over the child's no-data range (`fn outside_message()` in `attach.rs`) | the regraft walk, per evaluated edge | `combine_keyed()` |
| the parent posterior read directly (`EdgeSites::parent_posterior()`) | transition counts | transition counts |

`msg_to_child` itself leaves out the child's no-data sites: `compute_msg_to_child()` subtracts them from the counts (`removed`) and skips them in the explicit sites. Every reader that needs the outside posterior there rebuilds it from the parent, each in its own way. Leaves and internal nodes put the carried sites in different places. The forward pass splits the no-data range in three (`missing_everywhere`, `missing_in_child`, `under_indels`) to choose among them.

## Proposal: the outside message covers every site

Let `msg_to_child` hold the outside posterior at the child's no-data sites as well, in partial groups (ranges with one profile per state) and explicit sites, as the backward message holds the partial products. The child's no-data range enters as a `Factor::Missing` of the backward message, as it already does in `group_specs()` for the children's messages in the backward pass.

- The child's posterior is `combine_messages()` of `msg_from_parent` and `msg_to_parent` with `missing = [&[], child_no_data]`: `group_specs()` makes the groups where only the parent factor is present. `child_missing`, `child_outside`, `outside_groups()`, `SparseNodeState.outside` and the leaf/internal split go away; the posterior groups of a node are its `profile.partial`
- `outside_message()` of the walk becomes `forward.msg_to_child`, without the per-site fill
- Transition counts read the outside profile from `msg_to_child` at no-data sites, as at every other site
- The branch-length objective (`fixed_pairs()`) and the transition counts skip the pairs whose subtree factor is `Missing`, which they already must know to skip
- Sites without data anywhere: the root combine keeps its no-data range as a group of the prior alone, $\pi$, instead of excluding it. `GloballyMissing` and `SitePosterior::Equilibrium` go away

**Open point: the state key at sites without data.** Groups look profiles up by the Fitch state of the site. Internal nodes rebuild the inherited state there, but leaves and the root read `N` (`mark_unknown()`), and the root has no state to inherit. A group of the prior alone has the same profile for every state, so it can store it under the unknown character too, or the lookup can fall back to the single profile of a group. Settle this before the implementation; it decides whether `FixedProfiles` keeps its key.

**Cost.** One group per node and range pattern, against single sites in the walk today. The forward pass no longer subtracts the no-data sites from the counts; the groups carry their own counts. Rounding: $P(t)^\top \pi$ equals $\pi$ only to rounding, so posteriors at sites without data anywhere change in the last digits.

## Smaller items

- `fn fixed_pairs()` pairs the groups of the two messages of an edge by the first range of each group and subtracts listed sites with `saturating_sub`. A sweep over the merged range boundaries of both group indices, counting states per segment as `group_specs()` does, gives exact pair counts and removes `taken`, `listed_by()` and the fallback of `pair_of()`. It needs the node sequence, which `PathStates` provides
- `child_no_data` stays on the backward edge message: a topology change that moves a subtree (a hoist, a regraft) changes the no-data ranges of the ancestors on both sides, and `insert_new_node_obs()` sets the observations of the new node only, so the backward pass computes the no-data range itself in every update. Storing it in `SparseNodeObs` would need the same bottom-up refresh after every move
- The internal `non_char` mixes no-data ranges and Fitch-resolved gaps with data below ([kb/algo/ancestral.md](../algo/ancestral.md), "Sparse missing data"). This is the source of the gapped-parent sites, the `exclude` ranges of `group_specs()` and the relabelling by `own_state()`. Dense treats every gap as no data, so the marginal passes could read only the no-data range and leave resolved gaps to the output

Done on 2026-12-14: three copies of "sorted ranges contain a position" (`GloballyMissing::contains()`, `Query::is_missing()`, `sorted_ranges_contain()`) call `range_contains()`, and the state counts of `PathSeq::count_states()` use `add_state_counts()`, shared with `count_states()`.

## Issues

- [kb/issues/N-sparse-outside-posterior-held-in-five-places.md](../issues/N-sparse-outside-posterior-held-in-five-places.md)
- [kb/issues/N-sparse-fixed-pairs-pair-groups-by-first-range.md](../issues/N-sparse-fixed-pairs-pair-groups-by-first-range.md)

## Related

- [kb/proposals/sparse-shared-profiles-for-sites-without-data.md](sparse-shared-profiles-for-sites-without-data.md): partial groups and class-keyed profiles
- [kb/reports/2026-12-13-sparse-partial-groups-missing-data.md](../reports/2026-12-13-sparse-partial-groups-missing-data.md): measurements of the partial groups
