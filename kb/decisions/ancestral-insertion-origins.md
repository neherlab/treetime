# Start an independent substitution history at each insertion

**Status** — Implemented in v1, pending maintainer approval.

Dense and sparse marginal sequence inference condition on the resolved Fitch indel history. At a given alignment position, the nodes with a residue form a forest. Each component starts with its own equilibrium prior, whether it begins at the tree root or at an insertion. An unknown observation supplies no evidence and by itself starts no component.

## Rationale

Propagating a substitution message through a deletion connects residues whose common ancestor had no residue at that position. It lets the length of an insertion edge change the inferred relationship between independently inserted letters. For two independent single-residue components observed as A and G, the likelihood is $π_A π_G$ for every insertion edge length. Replacing the intervening gaps with unknown observations can restore a connected substitution history.

This choice conditions on a single history. It does not average over alternative indel placements. When two equally parsimonious resolutions yield different components, their likelihoods and reconstructed sequences can differ. Rerooting with a fixed history and rerunning Fitch at a new root are distinct operations.

## Consequences for inference

For a subtree likelihood $b$ at an insertion, the parent receives a state-independent factor $Z = ∑_i π_i b_i$. Include $\log Z$ once. The inserted residue has posterior $π_i b_i/Z$. The [dense pass](../../packages/treetime/src/partition/marginal/shared/pass.rs) and [sparse pass](../../packages/treetime/src/partition/marginal/sparse/backward.rs) implement this same rule.

Only sites covered at both endpoints contribute substitution time, transitions and branch-length dependence. Informative component origins contribute to equilibrium counts. The Poisson indel term remains separate. Disabling it with `--no-indels` leaves the independent substitution histories in effect. Likelihoods, fitted lengths, estimated model parameters and ancestral calls can therefore change relative to previous releases.

See the [analytic tests](../../packages/treetime/src/partition/marginal/__tests__/test_insertion_origins.rs), [worked example and validation](../proposals/insertion-substitution-origins.md) and [output rule for sites without evidence](ancestral-inherit-unsupported-calls.md).
