# Root Variable Indel Resolution: Default to Present

Variable indels at the root default to "present" (no gap). When the backward pass finds that some children have a gap and others have sequence at the same range, the root keeps sequence. The forward pass then resolves each child's indel state using the root (parent) state as tiebreaker.

The alternative is a majority rule, in which the root takes a gap when more of its children have a gap than have sequence.

## Mechanism

The backward pass in `packages/treetime/src/seq/indel.rs` (`resolve_indels_backward`) classifies each range across children:

- All children gapped (or gapped + unknown + variable): resolved gap
- Mixed gap and sequence: variable indel (stored in `BTreeSet<(usize, usize)>`)
- Only variable and unknown children, at least one variable: variable indel
- All children unknown, or no gapped child and at least one child with sequence: skipped

At the root, variable indels are not resolved. The `resolve_root_forward` function in `packages/treetime/src/partition/fitch/sub.rs` resolves substitution ambiguities but leaves indels untouched. The dense marginal path (`forward_post_dense` in `packages/treetime/src/partition/marginal/shared/pass.rs`) clears `variable_indel` at the root without resolving.

For non-root nodes, `resolve_indels_forward` in `packages/treetime/src/seq/indel.rs` uses the parent state as tiebreaker: if the parent has a gap, the child inherits it; if the parent has sequence, the child keeps sequence. This is standard Fitch parsimony behavior.

## Trade-off

On binary roots (2 children), both rules give the same root: a tie of 1 to 1 keeps sequence under a strict majority too.

On root polytomies (3 or more children) where gaps outnumber sequence, the majority rule places a gap at the root and needs fewer indel events, while this rule keeps sequence and puts a deletion on each gapped child. Example: at a root with 3 children, 2 of them gapped, the majority rule costs 1 insertion and this rule costs 2 deletions.

A root with 3 children is common: ML tree inference tools (IQ-TREE, RAxML, FastTree) infer unrooted trees, whose Newick form has three branches at the top, and a command that does not reroot keeps this root. Variable indels at the root are rare, since indels are infrequent relative to substitutions in the viral datasets TreeTime targets.

## Rationale

The rule needs only the ranges where children disagree (`BTreeSet<(usize, usize)>`), without a count of gapped children per range. No other step needs such counts, because at non-root nodes the forward pass takes the state of the parent.

Defaulting to "present" at the root treats the ancestral sequence as complete, with gaps as derived states. This is a reasonable biological prior for rooted phylogenies where the root represents the most recent common ancestor.
