# Uninformative root_state filtering in GTR inference

This document describes an intentional deviation from v0 in GTR inference from marginal profiles. v1 filters out alignment positions with uninformative marginal profiles when computing `root_state`, while v0 includes all positions regardless of signal content.

For dense partitions, `fn dense_root_state()` [packages/treetime/src/partition/marginal/shared/data.rs#L52-L74](../../packages/treetime/src/partition/marginal/shared/data.rs#L52-L74) computes `root_state`, gated by the field `filter_uninformative_root` (`true` for sequence partitions, [packages/treetime/src/partition/marginal/dense/partition.rs#L60](../../packages/treetime/src/partition/marginal/dense/partition.rs#L60)). Sparse partitions apply the same filter to every root profile (`fn add_root_profile()` in [packages/treetime/src/partition/marginal/sparse/transition_counts.rs](../../packages/treetime/src/partition/marginal/sparse/transition_counts.rs)). v0's equivalent code is at [packages/legacy/treetime/treetime/treeanc.py#L1608-L1613](../../packages/legacy/treetime/treetime/treeanc.py#L1608-L1613). Downstream, this affects equilibrium frequencies (pi), exchangeability matrix (W), and rate scalar (mu) in the GTR model.

The mugration path carries the same field but defaults to `false` (exact v0 parity), exposing the filter via `--filter-uninformative-root` (see [mugration-root-state-filtering.md](mugration-root-state-filtering.md)).

Datasets with gap-only columns are affected. Measured impact: on `lassa_L_50`, the elements of W shift by about 29% against the unfiltered `root_state` of v0.

## Background: GTR model and equilibrium frequencies

The General Time Reversible (GTR) model, introduced by Tavaré (1986), describes nucleotide substitution as a continuous-time Markov chain. It is the most general neutral, independent, finite-sites, time-reversible model for DNA sequence evolution. The model has two core components:

- Equilibrium frequencies (pi): A vector where `pi[k]` is the stationary probability of state k. At equilibrium, the fraction of positions in state k converges to `pi[k]`. For DNA, this is a 4-element vector (pi_A, pi_G, pi_C, pi_T) summing to 1.
- Exchangeability matrix (W): A symmetric matrix where `W[i,j]` describes the relative rate of exchange between states i and j. For DNA, this has 6 independent parameters representing rates between each nucleotide pair.

The instantaneous rate matrix Q combines these: `Q[i,j] = W[i,j] * pi[j]` for i != j, with diagonal elements set so rows sum to zero. The time-reversibility condition requires `pi[i] * Q[i,j] = pi[j] * Q[j,i]` (detailed balance), which allows likelihood calculations without knowing the root position (Tavaré, 1986).

Phylogenetic inference estimates these parameters from observed substitution patterns. The standard approach:

1. Count observed substitutions between states (nij matrix)
2. Estimate time spent in each state (Ti vector)
3. Use the root sequence composition as a prior on pi

The iterative solver in both v0 ([packages/legacy/treetime/treetime/gtr.py#L492-L599](../../packages/legacy/treetime/treetime/gtr.py#L492-L599)) and v1 (`fn infer_gtr_group()` [packages/treetime/src/gtr/infer_gtr/common.rs#L27-L161](../../packages/treetime/src/gtr/infer_gtr/common.rs#L27-L161)) updates pi according to this maximum-likelihood estimation formula:

```
pi[i] = (sum_j(nij[i,j]) + pc + root_state[i]) / (TINY + mu * sum_j(W[i,j]*Ti[j]) + sum(root_state) + pc)
```

The `root_state` vector appears in both numerator and denominator. It biases pi toward the composition observed at the tree root, providing a reasonable prior when substitution counts are sparse.

## How root_state is computed

Both v0 and v1 derive `root_state` from the root's marginal profile. The marginal profile is a 2D array of shape (L, n) where L is the alignment length and n is the number of states (4 for nucleotides). Each row is a probability distribution: `profile[pos, k]` is `P(state=k at position pos | all data)`.

These profiles come from Felsenstein's pruning algorithm (Felsenstein, 1981): a postorder traversal accumulates subtree likelihoods, then a preorder traversal combines them with outgroup information to produce the full marginal posterior.

To get `root_state`, the code takes the argmax of each row (most probable state) and counts how many positions map to each state.

## The problem: gap-only columns

An alignment column where all leaf sequences have gaps or ambiguous characters (N) carries no phylogenetic signal. No leaf constrains the ancestral state. The marginal profile at the root becomes uniform: `[1/n, 1/n, ..., 1/n]`.

For n=4 nucleotides, a gap-only column produces `profile[pos] = [0.25, 0.25, 0.25, 0.25]`.

The `argmax` of a uniform distribution is undefined mathematically. NumPy returns the lowest index (state 0). ndarray may return a different index due to floating-point differences in profile computation. Both are deterministic but implementation-dependent.

When v0 counts gap-only columns, it assigns them all to state 0 (or whichever state argmax selects). This adds an arbitrary bias to `root_state[0]` proportional to the number of gap-only columns in the alignment.

## v0: counts all positions

v0 counts every position unconditionally at [packages/legacy/treetime/treetime/treeanc.py#L1608-L1613](../../packages/legacy/treetime/treetime/treeanc.py#L1608-L1613):

```python
root_state = np.array([
    np.sum((self.tree.root.cseq == nuc) * self.data.multiplicity(mask=self.tree.root.mask))
    for nuc in self.gtr.alphabet
])
```

The `cseq` property returns the argmax sequence computed by `prof2seq()` at [packages/legacy/treetime/treetime/seq_utils.py#L271-L272](../../packages/legacy/treetime/treetime/seq_utils.py#L271-L272):

```python
idx = tmp_profile.argmax(axis=1)
seq = gtr.alphabet[idx]
```

NumPy's `argmax` returns the first index among ties, so gap-only columns contribute to `root_state[0]` (state A for nucleotides).

## v1: skips uninformative positions

v1 leaves out a position in two cases:

- **No observation**: no leaf of the tree has a state at the position. `fn dense_root_state()` skips these positions by the observation coverage of the root (`root_no_data`), also with the filter off ([gtr-transition-counts-skip-subtrees-without-data.md](gtr-transition-counts-skip-subtrees-without-data.md))
- **Uninformative profile**: the largest value of the profile row is at most `1/n + 1e-10` (`fn is_profile_informative()` [packages/treetime/src/gtr/infer_gtr/common.rs#L244-L247](../../packages/treetime/src/gtr/infer_gtr/common.rs#L244-L247)), for example because the observed states balance each other

Every other position adds 1 to the count of its most likely state.

For n=4, the threshold is `0.25 + 1e-10`. A gap-only column with `max = 0.25` fails the test and is excluded. An informative column (e.g., `[0.95, 0.02, 0.02, 0.01]`) has `max = 0.95 > 0.25 + 1e-10` and is included.

The `1e-10` epsilon accounts for floating-point roundoff. Profiles are computed through matrix exponentiations and normalizations that may not produce exactly `1/n`.

## Scientific rationale

Gap-only columns contain no evolutionary information. Their presence depends on alignment quality and sequencing coverage, not on the substitution process. Including them in `root_state` adds a prior that:

1. Varies unpredictably across datasets based on alignment gaps
2. Is assigned to an arbitrary state based on argmax tie-breaking
3. Has no biological interpretation

v1 excludes these positions because they should not influence equilibrium frequency estimation. The remaining informative positions provide a biologically meaningful prior.

Both approaches produce valid GTR models. The difference is whether alignment artifacts (gap columns) influence the prior on pi.

## Golden master tests

The capture script `packages/treetime/src/gtr/infer_gtr/__tests__/__fixtures__/gm_infer_gtr_dense_capture` replicates v0's nij/Ti accumulation from [packages/legacy/treetime/treetime/treeanc.py#L1556-L1572](../../packages/legacy/treetime/treetime/treeanc.py#L1556-L1572) without the edge sites that have no data below them, and applies both root rules of v1 to root_state. It calls `GTR.infer()` at [packages/legacy/treetime/treetime/gtr.py#L492-L599](../../packages/legacy/treetime/treetime/gtr.py#L492-L599) directly rather than `tt.infer_gtr()`, which would include v0's unfiltered root_state computation.

Test cases in `packages/treetime/src/gtr/infer_gtr/__tests__/test_gm_infer_gtr_dense.rs` compare v1 output against the modified capture: the synthetic trees at 1e-8 and six real datasets at 1e-6. The case `mpox_clade_ii_20` is disabled because it is slow.

Because the capture script applies v1's filter rather than capturing pure v0, this golden master validates v1 against a v1-derived expectation for `root_state`, not against v0. That oracle-integrity gap is tracked in [kb/issues/N-gtr-dense-golden-master-lacks-unfiltered-v0-case.md](../issues/N-gtr-dense-golden-master-lacks-unfiltered-v0-case.md).

## References

- Tavaré, Simon. 1986. "Some Probabilistic and Statistical Problems in the Analysis of DNA Sequences." _Lectures on Mathematics in the Life Sciences_ 17:57-86.
- Felsenstein, Joseph. 1981. "Evolutionary Trees from DNA Sequences: A Maximum Likelihood Approach." _Journal of Molecular Evolution_ 17(6):368-376. https://doi.org/10.1007/BF01734359
