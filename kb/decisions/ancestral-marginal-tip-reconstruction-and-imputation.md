# Marginal Tip Reconstruction and Missing-Data Imputation

> **Update for deterministic sparse reconstruction.** [Resolved histories](../algo/ancestral.md#sparse-derivation) supersede the independent marginal mode rule below for sites with no evidence in the descendant subtree. Those sites inherit the resolved parent residue. Imputation also applies to Fitch output. The historical behavior below explains the original bug and the dense reference.

This document records a correctness fix and a restored v0 behavior in the v1 Rust marginal ancestral reconstruction, together with the flag surface that controls tip output. The changes affect how leaf (tip) sequences are emitted by `treetime ancestral --method-anc=marginal` and `treetime timetree`, and how internal nodes without descendant data are reconstructed.

## Background

Marginal reconstruction runs a backward and a forward message-passing pass over the tree, producing a per-site posterior at every node. The v1 sparse backend compresses invariant sites via Fitch parsimony and stores only variable positions densely; the dense backend stores a full posterior matrix. Both backends emit a reconstructed sequence per node, read back by the node-data JSON serializer and the reconstructed-FASTA writer.

## Problem: tip corruption (C3)

The sparse backend reconstructed every non-root node, leaves included, by cloning the parent's reconstructed sequence and re-applying the edge's substitutions and indels, then overwriting only the node's own posterior-variable positions. A leaf that is Fitch-equal to its parent at a site carries no variable entry there, so it inherited the parent's most-likely state and lost its own observed nucleotide.

Concretely, on `(A:0.4,B:0.1)` with `A=ACGT` and `B=GCGT`, the root's most-likely state at position 0 is `G`. The sparse tip `A` was emitted as `GCGT` even though its reported mutation `G1A` was correct. The mutation record and the emitted sequence disagreed.

The same overwrite ran before the per-edge maximum-likelihood substitutions (`ml_subs`) were computed, so on some edges the corrupted tip also dropped the real parent-to-tip substitution from the reported mutations. This broke the invariant that applying an edge's mutations to the parent sequence reproduces the child sequence.

The dense backend never had this defect: it keeps each leaf's observed sequence and derives leaf mutations by comparing most-likely states.

Removing leaves from the parent chain did not remove the chain itself, and the same inheritance defect remained on internal nodes wherever an ancestor's most-likely state deviates from parsimony, and wherever a node inherited a deletion. Those cases, and the representation change that resolves them, are recorded in [The sparse stored sequence is the parsimony chain](ancestral-marginal-sparse-parsimony-chain.md).

## Problem: missing data never resolved (C1)

Ambiguous (`N`, IUPAC) and unknown tip positions were stored as unresolved and re-filled with the unknown character. They were never resolved to an inferred state, regardless of any flag. v0 resolves them: its marginal leaf pass computes a full posterior at each tip and assigns the most-likely state, replacing ambiguous characters with the inferred value (`def TreeAnc.preorder_traversal_marginal()` in `packages/legacy/treetime/treetime/treeanc.py`).

## Decision

### Tips reconstruct from their own state

Leaves are reconstructed from their own observed data, not by chaining through the parent. The sparse forward pass no longer overwrites a leaf's stored sequence with the parent-chained reconstruction; the leaf keeps its observed input, mirroring the dense backend. This restores the observed tip states (C3) and restores the parent-to-tip substitutions the corruption dropped, so `parent + mutations == child` holds on every edge and the two backends agree.

### Imputation restores v0 behavior

With imputation enabled, every ambiguous or unknown tip position resolves to the argmax of the tip's marginal posterior, leaving gaps as gaps (a gap is inferred structure, not missing data). The posterior is the parent marginal evolved across the tip's branch, restricted by the observed ambiguity mask, matching v0's per-leaf marginal profile. The parent state is not simply copied, because on a long tip branch the evolved posterior can differ from the parent's most-likely state.

The dense backend takes the argmax of the stored per-site leaf profile at imputed positions; the sparse backend evolves the stored parent-to-child message across the branch and takes the argmax under the observed ambiguity mask. The two backends produce identical tip sequences.

### Leaf-branch mutations follow the emitted tip

Edge mutations are derived from the emitted node sequences, so a leaf-branch mutation compares the parent state with the tip as emitted. The rule applies to the `ancestral` and `timetree` commands, with Fitch, dense and sparse marginal reconstruction and amino-acid CDS tracks. `optimize` still writes the most-likely-state substitutions of the reconstruction engine: [kb/issues/M-optimize-mutations-not-derived-from-emitted-sequences.md](../issues/M-optimize-mutations-not-derived-from-emitted-sequences.md).

- **Observed tip letters**: without imputation the tip keeps its observed letter, and the mutation reports it, including IUPAC ambiguity codes and `N`. A parent `C` and an observed `K` at position 4220 give `C4220K`. This matches v0, whose `fn mutations` in `packages/legacy/treetime/treetime/treeanc.py` compares the parent with the raw alignment row when tip states are not reconstructed
- **Imputed tip letters**: with imputation the tip letter is the argmax, and so is the mutation
- **Gaps**: gaps stay indels and never appear in substitutions
- **Internal states without descendant data**: at a column where no descendant of an internal node has data, marginal reconstruction (dense and sparse) gives the node the most likely state of its marginal posterior, as v0 does. The posterior there is the message from the rest of the tree, so a clade without data takes the state its parent implies, and a column without data in any tip takes the most likely state of the equilibrium frequencies. Changes to `N` therefore appear on each tip below such a node, for example `A5N` on every tip of the clade, as augur with v0 reports them. Fitch reconstruction keeps `N` at such a node, as v0's `_fitch_anc` does, which treats `N` as a state of its own; there the derivation keeps the transitions into and out of the node, for example `A5N` above it and `N5A` below it on an imputed tip, so `parent + mutations == child` holds on every edge. Such a node below a gapped parent inherits the gap, as in v0 ([ancestral-dense-gap-rule-observed-leaf-gaps.md](ancestral-dense-gap-rule-observed-leaf-gaps.md))
- **Mutation divergence units**: outputs that count mutations as divergence (`--divergence-units=mutations`) count a substitution only when the parent and child states share no nucleotide, as `augur refine` does. `C4220K` counts, and `C4220N` or `G4220K` do not

The core keeps the complete mutation list. The written outputs omit mutations whose parent or child state is the alphabet's fully ambiguous letter (`N` for nucleotides, `X` for amino acids), as v0 does in `fn export_sequences_and_tree` of `packages/legacy/treetime/treetime/CLI_io.py`. Other ambiguity codes such as `K` stay, so `C4220K` is written and `C4220N` is not.

- **One filter**: `struct UnknownMutationFilter` in `packages/app-output/src/mutation_filter.rs` applies when each command builds its output maps, so Newick and Nexus comments, Auspice JSON, and augur node data (nucleotide and amino-acid mutations) agree. Hiding keeps the written mutations consistent: when a hidden `A5N` sits above an unknown node and `N5G` below it, the filter writes `A5G` on the lower edge, so the root plus the written mutations rebuilds every node, with `N` read as missing data
- **`--report-ambiguous`**: on `ancestral` and `timetree`, the flag keeps the omitted mutations. `optimize` and `prune` have no such flag and always apply the default filter
- **UShER MAT**: the MAT outputs always hide transitions from and to `N` in the same way, independent of `--report-ambiguous`. UShER MAT requires a determined parent nucleotide (`get_nt(m.par_nuc)` is asserted in `src/mutation_annotated_tree.cpp` of UShER at revision `ac9c982d`) and treats `N` as missing data, so an `N` node keeps its parent's state in MAT. MAT encodes an ambiguous child state such as `K` as the list of its nucleotides, as UShER itself does
- **Divergence**: mutation divergence units count from the complete list and are unaffected by the filter, because a change to or from `N` never counts as a state change

### Flag surface

Two orthogonal flags control tip output on both `ancestral` and `timetree`:

- `--include-leaves` emits reconstructed tip sequences in addition to internal nodes.
- `--impute-missing-data` resolves ambiguous and unknown tip states to the most likely inferred state.

`--reconstruct-tip-states` is retained as the v0-compatible alias enabling both. The app-server request contracts expose all three fields with the same alias semantics. Under `--method-anc=parsimony`, imputation has no posterior to draw from; `--impute-missing-data` is a no-op that logs a warning rather than failing, so a caller that always passes `--reconstruct-tip-states` still runs, and `--include-leaves` still emits observed tips.

## Consistency of output paths

The node-data JSON serializer reads each partition's stored sequence. Reconstruction now writes that stored sequence for both backends (the dense backend previously re-derived tips from the profile and re-stamped the unknown character on every serialization), so the JSON, the reconstructed FASTA, and the sparse and dense backends all agree. Tips are always reconstructed into the stored sequence so the serializer reflects the corrected, flag-aware result; `--include-leaves` gates only whether tips are emitted to the reconstructed-FASTA stream.

## Numerical impact

Emitted tip sequences change: previously corrupted canonical tip states are restored to their observed values, and, under imputation, ambiguous and unknown tip positions resolve to the marginal argmax (matching v0). The tip reconstruction leaves internal-node and root sequences, per-internal-edge mutations, and the marginal log-likelihood unchanged. The rule for internal states without descendant data replaces `N` at such nodes with the most likely state, which moves the changes to `N` from the edge above the node to the edges of its tips and leaves the log-likelihood unchanged. Tip-edge mutations change only where the previous corruption dropped a real substitution; they now satisfy `parent + mutations == child` and match the dense backend. Without imputation, tip-edge mutations at ambiguous tip positions report the observed letter instead of the tip's most-likely state; at unknown (`N`) tip positions the written outputs omit the mutation unless `--report-ambiguous` is set.
