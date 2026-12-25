# Gap and unknown semantics in the sparse parsimony representation

Proposed for `rust` at `3cba229e2`. Paths below are relative to `packages/treetime/src` unless specified.

This fixes the meaning of the two interval sets every node observation carries, `gaps` and `unknown`, and gives their re-derivation after a topology change one owner. It refines step 2 of [sparse reconstruction and observation overlays](sparse-reconstruction-output.md), "Give each kind of missingness one owner", by settling the precedence question that step leaves open. It does not change the indel resolution rules themselves, which stay as recorded in [root variable indel resolution](../decisions/ancestral-root-variable-indel-resolution.md). The redundant `non_char` field is treated in [N-fitch-sparse-representation-cleanups.md](../issues/N-fitch-sparse-representation-cleanups.md).

## Contract

A node observation classifies every position into exactly one of three cases.

| Case | Meaning | State of the node | Events on its edges |
| --- | --- | --- | --- |
| Residue | A letter is observed or inferred from data below | The letter | Substitutions as resolved |
| `gaps` | Absence is observed or inferred from data below | Gap | Deletions and insertions as resolved |
| `unknown` | Nothing at all is observed below, neither a letter nor a deletion | Whatever the parent has | None |

A gapped descendant is evidence, not an absence of evidence. A position is `unknown` only where no descendant observed any state. This is what `compute_node_ranges` already computes at construction (`seq/indel.rs:38`): a position with a gapped child becomes a consensus gap, and only positions with no gap evidence anywhere below become `unknown`.

Two rules follow, and both hold at every node, at every stage, and after every topology edit:

- **Exclusivity.** `gaps` and `unknown` do not overlap. Where an inherited gap would otherwise land on an `unknown` position, `unknown` wins: the node keeps making no claim, and replay from the parent supplies the gap.
- **Silence.** No event is placed on an edge at a position where either endpoint is `unknown`. A subtree without data contributes nothing to the event stream, whatever its parent holds.

### Why `unknown` wins

The two readings agree on the replayed sequence while the topology is fixed, so the choice only shows up under a move. Consider a node whose subtree has no data at a position, below a gapped parent, moved under a parent that has sequence:

- If the node is held to be a gap, the move must emit a deletion on the new parent edge, inventing an event from a subtree that observed nothing.
- If the node is held to be `unknown`, it inherits the new parent's letter and nothing is emitted.

Only the second satisfies the silence rule, so exclusivity must resolve in favour of `unknown`.

## Current behaviour

The three stages disagree, which is the defect this proposal removes. All four observations below come from reading the code, not from running it.

- **Construction** keeps them disjoint, by the consensus-gap definition above.
- **The Fitch forward pass** creates the overlap. `resolve_indels_forward` reaches its trailing `} else if in_parent {` (`seq/indel.rs:180`) for a position that is `unknown` in the node and gapped in the parent, because the deletion branch needs `in_node` and the insertion branch is guarded by `!in_non_char` (`seq/indel.rs:168`). The position is pushed into the new gaps, which `partition/fitch/passes.rs:319` then assigns, while `unknown` is left untouched. The sequence still reads `N`, since `finalize_sequence_forward` fills `unknown` after `gaps`, so only the stored sets disagree. The insertion guard is correct as it stands and implements the silence rule.
- **Rerooting** resolves the overlap towards gaps: `unknown = range_difference(&without_data, &obs.gaps)` (`partition/marginal/sparse/reroot.rs:121`), so a position in both drops out of `unknown` and stays a gap. On the nodes a reroot touches, missing data is reclassified as a deletion.
- **Regraft** resolves it towards `unknown`: the per-position rewrite returns the unknown state before testing the consensus gaps (`optimize/topology/regraft.rs:348`), so new positions respect exclusivity, although `rewritten_obs` carries any pre-existing overlap through in the gaps it keeps from outside the candidate window (`optimize/topology/regraft.rs:449`).

Two further sites derive gaps from a replayed sequence and so pick up inherited gaps at positions with no data: `insert_new_node_obs` through `find_letter_ranges` (`optimize/topology/new_node_obs.rs:59`), and the gap positions of `rewritten_obs`.

## Proposed sequence of changes

### 1. Pin the current behaviour down

- Build a fixture with an internal clade that is entirely unknown at a range, a sibling carrying a deletion over that range, and a parent that therefore resolves to a gap. This is the case that produces the overlap; confirm it fires before changing anything.
- Assert `gaps ∩ unknown = ∅` over every node after construction, after a reroot, and after a regraft. Expect the first and third to pass and the second to fail, and record which nodes differ.
- Record the reroot reclassification separately: for the fixture above, capture the `unknown` ranges of the path nodes before and after a reroot and show the positions that move from `unknown` into `gaps`.

### 2. Make the forward pass preserve exclusivity

- In `resolve_indels_forward`, do not push a position into the new gaps from the trailing `in_parent` branch when it is `unknown` in the node and not already a node gap. Keep the `in_parent && in_vi` case inheriting the parent's gap, which is the documented tiebreak for variable indels.
- Pass the node's `unknown` to the function rather than deriving the distinction from `non_char`, so the three cases are named at the call site.
- Leave the insertion guard and the deletion branch alone. The deletion branch cannot fire under an unknown parent: a gapped child puts the position into the parent's consensus gaps, which keeps it out of the parent's `unknown`.

### 3. Give the re-derivation one owner

`unknown` is root-dependent, since "below" is defined by the root, so every topology edit has to re-derive it for the nodes whose descendant set changed. Four implementations exist today: `backward_ranges` at construction, `refresh_internal_obs` after a reroot, `compute_node_ranges` inside `new_node_obs` after an insertion, and the per-position rewrite in regraft.

- Extract one routine that recomputes `unknown` and restores exclusivity for a given set of nodes, bottom-up, using the construction classification. Have the reroot, regraft and insertion paths call it instead of each deriving the intersection themselves.
- For rerooting the affected set is the nodes on the path between the old and new root. `regrouped_nodes` already collects exactly those, as the endpoints of the inverted edges together with the split and merged edges.
- Where a node becomes `unknown` at a position it previously held as a gap, the deletion that justified that gap now sits in the subtree on the other side of the root. Check that replay through the inverted edges still yields the right states there; this is the case most likely to need care.

### 4. Align the sites that derive gaps from a replayed sequence

- Subtract `unknown` from the gaps that `insert_new_node_obs` derives through `find_letter_ranges`, and from the gap positions of `rewritten_obs`.
- Once exclusivity holds everywhere, decide whether `gaps` stays a stored cache of the replayed gap state or becomes derived, together with the `non_char` question in the cleanup issue.

## Open questions

- Whether `unknown` should be stored at all, rather than derived in one postorder sweep whenever it is needed. Storing it is what forces every topology edit to maintain it; deriving it costs a sweep per edit.
- Whether the silence rule should be enforced at event construction, as an assertion that no emitted event touches a position where either endpoint is `unknown`, rather than relied on through the guards in each branch.
- How this interacts with segment graphs, where "below" is scoped per segment through `Inheritance`.

## Validation

- `gaps ∩ unknown = ∅` holds for every node after construction, reroot, regraft, and the optimize loop, as a debug assertion exercised by the existing sparse tests.
- No event is emitted at a position where either endpoint is `unknown`, checked over the fixture of step 1.
- Ancestral and timetree outputs on the `data/` datasets are unchanged except at the positions the reroot previously reclassified; those are listed and reviewed.
- A reroot followed by its inverse returns every node observation to its original ranges.
