# Marginal Tip Reconstruction and Missing-Data Imputation

This document records a correctness fix and a restored v0 behavior in the v1 Rust marginal ancestral reconstruction, together with the flag surface that controls tip output. The changes affect how leaf (tip) sequences are emitted by `treetime ancestral --method-anc=marginal` and `treetime timetree`, and how internal nodes without descendant data are reconstructed.

## Background

Marginal reconstruction runs a backward and a forward message-passing pass over the tree, producing a per-site posterior at every node. The v1 sparse backend compresses invariant sites via Fitch parsimony and stores only variable positions densely; the dense backend stores a full posterior matrix. Both backends emit a reconstructed sequence per node, read back by the node-data JSON serializer and the reconstructed-FASTA writer.

## Problem: tip corruption

The sparse backend reconstructed every non-root node, leaves included, by cloning the parent's reconstructed sequence and re-applying the edge's substitutions and indels, then overwriting only the node's own posterior-variable positions. A leaf that is Fitch-equal to its parent at a site carries no variable entry there, so it inherited the parent's most-likely state and lost its own observed nucleotide.

Concretely, on `(A:0.4,B:0.1)` with `A=ACGT` and `B=GCGT`, the root's most-likely state at position 0 is `G`. The sparse tip `A` was emitted as `GCGT` even though its reported mutation `G1A` was correct. The mutation record and the emitted sequence disagreed.

The same overwrite ran before the per-edge maximum-likelihood substitutions (`ml_subs`) were computed, so on some edges the corrupted tip also dropped the real parent-to-tip substitution from the reported mutations. This broke the invariant that applying an edge's mutations to the parent sequence reproduces the child sequence.

The dense backend never had this defect: it keeps each leaf's observed sequence and derives leaf mutations by comparing most-likely states.

Removing leaves from the parent chain did not remove the chain itself, and the same inheritance defect remained on internal nodes wherever an ancestor's most-likely state deviates from parsimony, and wherever a node inherited a deletion. Those cases, and the representation change that resolves them, are recorded in [ancestral-marginal-sparse-parsimony-chain.md](ancestral-marginal-sparse-parsimony-chain.md).

## Problem: missing data never resolved

Ambiguous (`N`, IUPAC) and unknown tip positions were stored as unresolved and re-filled with the unknown character. They were never resolved to an inferred state, regardless of any flag. With `reconstruct_tip_states=True`, v0 resolves them: its marginal leaf pass computes a full posterior at each tip and assigns the most-likely state, replacing ambiguous characters with the inferred value (`def TreeAnc.preorder_traversal_marginal()` in `packages/legacy/treetime/treetime/treeanc.py`).

## Decision

### Tip observations and missing data

Without imputation, a tip retains its input letters, including ambiguity codes, unknowns and gaps. With imputation, a known base stays fixed, an ambiguity code restricts the possible bases, and an observed gap stays a gap.

- **Dense marginal**: choose the most likely state of the tip posterior, as in v0. On a long branch this can differ from the state of the parent.
- **Sparse marginal**: use the resolved history ([kb/algo/ancestral.md](../algo/ancestral.md#sparse-derivation)). Where all descendants are unknown, inherit the parent's state, including a deletion. This also applies to an imputed tip and to a parent drawn by posterior sampling. At a root with no information, the marginal model supplies the equilibrium probabilities.
- **Fitch**: use the states from the parsimony reconstruction when imputation is requested.

For example, if a parent carries a deletion and a tip has `N`, sparse imputation keeps the gap. Dense imputation can assign a nucleotide from the tip posterior. This difference is intentional. It does not change the tip observation used in the likelihood.

### Leaf-branch mutations follow the emitted tip

Edge mutations are derived from the emitted node sequences, so a leaf-branch mutation compares the parent state with the tip as emitted. The rule applies to the `ancestral` and `timetree` commands, with Fitch, dense and sparse marginal reconstruction and amino-acid CDS tracks. `optimize` still writes the most-likely-state substitutions of the reconstruction engine: [kb/issues/M-optimize-mutations-not-derived-from-emitted-sequences.md](../issues/M-optimize-mutations-not-derived-from-emitted-sequences.md).

- **Observed tip letters**: without imputation the tip keeps its observed letter, and the mutation reports it, including IUPAC ambiguity codes and `N`. A parent `C` and an observed `K` at position 4220 give `C4220K`. This matches v0, whose `fn mutations` in `packages/legacy/treetime/treetime/treeanc.py` compares the parent with the raw alignment row when tip states are not reconstructed
- **Imputed tip letters**: use the resolved tip state in the mutation, including the inserted letters when a gap ends
- **Gaps**: gaps stay indels and never appear in substitutions
- **Mutation divergence units**: outputs that count mutations as divergence (`--divergence-units=mutations`) count a substitution only when the parent and child states share no nucleotide, as `augur refine` does. `C4220K` counts, and `C4220N` or `G4220K` do not

By default, written outputs omit mutations whose parent or child state is the alphabet's fully ambiguous letter (`N` for nucleotides, `X` for amino acids), as v0 does in `fn export_sequences_and_tree` of `packages/legacy/treetime/treetime/CLI_io.py`. Other ambiguity codes such as `K` stay, so `C4220K` is written and `C4220N` is not.

- **One filter**: `struct UnknownMutationFilter` in `packages/app-output/src/mutation_filter.rs` applies when each command builds its output maps, so Newick and Nexus comments, Auspice JSON, and augur node data (nucleotide and amino-acid mutations) agree. Hiding keeps the written mutations consistent: when a hidden `A5N` sits above an unknown node and `N5G` below it, the filter writes `A5G` on the lower edge, so the root plus the written mutations rebuilds every node, with `N` read as missing data
- **`--report-ambiguous`**: on `ancestral` and `timetree`, the flag keeps the omitted mutations. `optimize` and `prune` have no such flag and always apply the default filter
- **UShER MAT**: the MAT outputs always hide transitions from and to `N` in the same way, independent of `--report-ambiguous`. UShER MAT requires a determined parent nucleotide (`get_nt(m.par_nuc)` is asserted in `src/mutation_annotated_tree.cpp` of UShER at revision `ac9c982d`) and treats `N` as missing data, so an `N` node keeps its parent's state in MAT. MAT encodes an ambiguous child state such as `K` as the list of its nucleotides, as UShER itself does
- **Divergence**: mutation divergence units count from the complete list and are unaffected by the filter, because a change to or from `N` never counts as a state change

### Flag surface

The following options control output on `ancestral` and `timetree`:

- `--include-leaves` includes tips in the FASTA output.
- `--impute-missing-data` resolves ambiguous and unknown tip states as described above.
- `--reconstruct-tip-states` enables both options.

`homoplasy` writes no FASTA output and has only `--impute-missing-data`.

### Consistency of output paths

By default, `ancestral --output-node-data` writes the root sequence and branch mutations. Add `--node-data-sequences` for full sequences at all nodes, including tips, regardless of the FASTA selection. The mutation list uses the same reported letters whether the command writes sequences or only mutations. This also applies to insertions when reassembling partitions of an alignment.
