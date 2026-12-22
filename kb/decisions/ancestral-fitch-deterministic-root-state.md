# Fitch Root Ambiguity: Deterministic Selection

This document describes an intentional deviation from v0 behavior in the v1 Rust implementation. The change affects root sequence reconstruction at positions where Fitch parsimony produces multiple equally optimal states. v1 resolves this in `resolve_root_forward()` at `packages/treetime/src/partition/fitch/sub.rs#L113`, while v0 handles it in `_fitch_anc()` at `packages/legacy/treetime/treetime/treeanc.py#L615-L617`. The change applies to any phylogenetic tree where the backward pass leaves root positions ambiguous.

## Fitch Parsimony Algorithm

Walter M. Fitch introduced the maximum parsimony algorithm in 1971 (Fitch, W. M. "Toward defining the course of evolution: minimum change for a specific tree topology." _Systematic Zoology_ 20(4):406-416, 1971). The algorithm finds ancestral character states that minimize the total number of state changes across a phylogenetic tree.

### The Two-Pass Algorithm

Fitch parsimony operates in two passes over the tree:

**Backward pass (leaves to root)**: At each internal node, compute the set of states that could be ancestral without requiring an extra mutation. For a node with children having state sets S1 and S2:

- If S1 and S2 overlap, the node's state set is their intersection (S1 ∩ S2)
- If S1 and S2 are disjoint, the node's state set is their union (S1 ∪ S2), and the parsimony score increases by 1

**Forward pass (root to leaves)**: Assign concrete states to each node. For non-root nodes:

- If the parent's assigned state is in this node's state set, use the parent's state (no mutation)
- Otherwise, pick any state from this node's state set (one mutation)

### Root Ambiguity

At the root, there is no parent to constrain the choice. When the backward pass produces a state set with multiple elements (e.g., {A, T}), any choice is equally parsimonious. Mathematically, if the root state set R has |R| > 1 elements, all states in R produce the same minimum parsimony score. The algorithm must select one state to proceed with the forward pass.

This selection does not affect the parsimony score, but it determines the reconstructed root sequence. Since the forward pass propagates the root's state downward (preferring parent states when possible), the root choice can affect ancestral sequences at all internal nodes.

## v0 Implementation: Random Selection

v0 resolves root ambiguity using a random number generator in `packages/legacy/treetime/treetime/treeanc.py#L615-L617`:

```python
self.tree.root._cseq = np.array(
    [k[self.rng.integers(len(k)) if len(k) > 1 else 0] for k in self.tree.root.state]
)
```

For each position, `self.tree.root.state[i]` contains the candidate list. On a multifurcation, this list can include repeated states and states of higher cost (`packages/legacy/treetime/treetime/treeanc.py#L659-L663`). When this list has more than one element, `self.rng.integers(len(k))` selects a uniformly random index. The RNG is initialized at construction time in `packages/legacy/treetime/treetime/treeanc.py#L163` with `np.random.default_rng(seed=rng_seed)`.

Different seeds can produce different root sequences, and thus different ancestral reconstructions at internal nodes.

Note: The v0 logging code at `packages/legacy/treetime/treetime/treeanc.py#L612` claims to choose `state[amb][0]` but the actual selection at line 616 uses the RNG. This is a logging inconsistency in v0.

## v1 Implementation: Deterministic Selection

The Fitch forward pass calls `resolve_root_forward()` (`packages/treetime/src/partition/fitch/sub.rs#L113`) at the root, which resolves every ambiguous position with `choose_state()` (`packages/treetime/src/partition/fitch/sub.rs#L177`). `choose_state()` takes the first state of the set in the order of the alphabet (`Alphabet::first_canonical()`, `packages/treetime/src/alphabet/alphabet.rs#L244`). For nucleotides the order is A, C, G, T: the set {A, T} gives A, and {C, G} gives C. For amino acids the stop codon `*` comes last, so an ambiguous set gives a stop codon only when it holds no amino acid.

`choose_state()` also resolves a non-root node whose set does not contain the state of its parent. At a node with three or more children the set itself differs from v0 ([ancestral-fitch-plurality-on-multifurcations.md](ancestral-fitch-plurality-on-multifurcations.md)).

## Rationale

v1 prioritizes reproducibility: identical input always produces identical output, independent of any seed parameter. The systematic preference for states early in the alphabet is acceptable because:

1. Fitch is a preprocessing step: In the standard TreeTime pipeline, Fitch parsimony provides initial ancestral estimates that the marginal maximum likelihood pass subsequently refines. The ML pass computes posterior probabilities from the GTR substitution model independently of Fitch assignments.

2. Parsimony score is unaffected: All states in an ambiguous set are equally parsimonious by definition. The choice affects only which equally-optimal reconstruction is returned.

3. Determinism aids validation: For standalone parsimony usage (`--method-anc parsimony`), deterministic output simplifies testing and debugging. Comparing outputs across runs or implementations does not require controlling for random seed effects.

## Numerical Impact

The root sequence can differ from v0 at ambiguous positions. All downstream Fitch-assigned sequences at internal nodes can differ where their state sets included the root's chosen state. With a given substitution model, the marginal ML pass remains unaffected because it computes profiles from the GTR model independently of Fitch assignments. With `--model=infer`, the initial GTR comes from the Fitch substitution counts (`infer_gtr_fitch()`, `packages/treetime/src/partition/fitch/gtr_inference.rs#L13`), so the root choice can change the inferred model and the marginal result with it.
