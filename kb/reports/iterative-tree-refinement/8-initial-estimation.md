# Chapter 8: Initial branch length estimation

Previous: [Chapter 7: Polytomy resolution](7-polytomy-resolution.md) | Next: [Chapter 9: The iteration loop](9-iteration-loop.md)

## Why initial guesses matter

The iteration loop ([Chapter 9](9-iteration-loop.md)) starts from initial branch lengths and refines them. The quality of the starting point affects convergence speed and correctness under multimodal likelihoods ([Chapter 5](5-branch-length-optimization.md)).

The input tree from the tree builder provides reasonable estimates. By default (`--initial-branch-lengths auto`) v1 keeps them and estimates only missing or invalid lengths, and zero lengths on edges with indels, from the alignment data before the first optimization iteration. `always` replaces every length, and `never` rejects a tree that needs an estimate.

## The basic idea

The simplest initial guess is the fraction of positions where parent and child differ:

```
initial_bl = #differences / alignment_length
```

This is biased: multiple hits (two substitutions at the same position) appear as one difference. The true substitution count is higher than the observed difference count, with the bias growing for longer branches. For short branches (typical in viral phylogenetics), the bias is small.

## v0: Hamming distance with Brent bracket

v0 computes the fraction of positions that differ between parent and child, from the sequences or as the expected value under both profiles, and uses its square root as the middle point of the bracket:

```python
bracket=[-np.sqrt(ttconf.MAX_BRANCH_LENGTH), np.sqrt(hamming_distance), np.sqrt(ttconf.MAX_BRANCH_LENGTH)]
```

Brent's method starts there. Since Brent searches within `t` in `[0, 4.0]` regardless of starting point, the initial guess mainly affects convergence speed, not final accuracy.

v0 code: `optimal_t_compressed()` in [`packages/legacy/treetime/treetime/gtr.py#L816-L920`](../../../packages/legacy/treetime/treetime/gtr.py#L816-L920).

## v1: substitution count from marginal profiles

v1 counts substitutions from the marginal reconstruction and divides by the **effective alignment length** -- positions where both parent and child have a known, non-gap state:

```
initial_bl = #subs / effective_length
```

For sparse partitions, substitutions come from the marginal estimate of each edge. For dense partitions, substitutions come from MAP states (argmax of node posteriors). Gap positions are excluded from both numerator and denominator, giving correctly scaled rates for gappy alignments. An edge without substitutions but with indels starts at the indel count divided by the indel rate.

v1 code: `guess_initial_branch_lengths()` in [`packages/treetime/src/optimize/dispatch.rs#L210-L256`](../../../packages/treetime/src/optimize/dispatch.rs#L210-L256).

## The GTR model interaction

The initial guess runs before the first optimization iteration but after the GTR model has been fitted. A subtlety: the marginal reconstruction (from which substitutions are counted) depends on the GTR model. v1 therefore fits an inferred model first, from the substitution counts of the Fitch reconstruction, and runs the marginal reconstruction with the fitted model.

v1 code: the sequence in `fn optimize_graph()` at [`packages/treetime/src/optimize/pipeline.rs`](../../../packages/treetime/src/optimize/pipeline.rs):

```
1. Compress sequences (Fitch); dense partitions need this only for an inferred model
2. Fit the GTR model from the Fitch counts, or build the named model
3. Run the marginal reconstruction with this model
4. apply_initial_guess()                       <-- uses the marginal profiles
5. Reroot, when requested
6. Enter optimization loop
```

## References

- Felsenstein, J. 1981. "Evolutionary Trees from DNA Sequences." _J. Mol. Evol._ 17:368-376. https://doi.org/10.1007/BF01734359
- Sagulenko, P., V. Puller, and R. A. Neher. 2018. "TreeTime." _Virus Evol._ 4(1):vex042. https://doi.org/10.1093/ve/vex042
