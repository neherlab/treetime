# TN93 model ignores kappa parameters due to alphabet mismatch

## v0 location

`TN93()` (`#TN93`) [packages/legacy/treetime/treetime/nuc_models.py#L193-L240](../../packages/legacy/treetime/treetime/nuc_models.py#L193-L240)

## Erratum

`TN93()` constructs a 4x4 rate matrix W with kappa1/kappa2 transition/transversion parameters, validates pi against the 4-state `nuc_nogap` alphabet, but passes the 5-state `nuc` alphabet (A,C,G,T,-) to the GTR constructor. `GTR.assign_rates()` (`#assign_rates`) detects the dimension mismatch (4x4 matrix vs 5-state alphabet) and replaces W with a uniform 5x5 rate matrix, and the 4-state pi with uniform frequencies. TN93 therefore behaves as JC69 on the 5-state alphabet, whatever kappa1, kappa2, and pi are.

## Evidence

- [packages/legacy/treetime/treetime/nuc_models.py#L224-L227](../../packages/legacy/treetime/treetime/nuc_models.py#L224-L227): creates 4x4 W matrix with kappa1/kappa2
- [packages/legacy/treetime/treetime/nuc_models.py#L230](../../packages/legacy/treetime/treetime/nuc_models.py#L230): validates pi against `alphabets['nuc_nogap']` (4 states) - correct
- [packages/legacy/treetime/treetime/nuc_models.py#L238](../../packages/legacy/treetime/treetime/nuc_models.py#L238): passes `alphabet=alphabets['nuc']` (5 states) to GTR constructor - wrong
- `GTR.assign_rates()` (`#assign_rates`) at [packages/legacy/treetime/treetime/gtr.py#L266-L271](../../packages/legacy/treetime/treetime/gtr.py#L266-L271): logs a warning at verbosity=4 (rarely seen) and replaces W with uniform rates
- The other models with a 4x4 rate matrix (K80, HKY85, T92) pass `nuc_nogap` to the GTR constructor [packages/legacy/treetime/treetime/nuc_models.py#L70](../../packages/legacy/treetime/treetime/nuc_models.py#L70), [#L156](../../packages/legacy/treetime/treetime/nuc_models.py#L156), [#L188](../../packages/legacy/treetime/treetime/nuc_models.py#L188)

## v0 impact

TN93 is non-functional. Any analysis specifying `--gtr=tn93` runs with JC69 rates.

## v1 status

`fn tn93()` in [packages/treetime/src/gtr/get_gtr.rs](../../packages/treetime/src/gtr/get_gtr.rs) takes the state count from its nucleotide alphabet, which has no gap state, and passes W and pi of that size. A size mismatch stops the run: `fn check_parameters()` in [packages/treetime/src/gtr/gtr.rs](../../packages/treetime/src/gtr/gtr.rs) returns an error when W or pi does not match the number of states.

## References

- Tamura, Koichiro, and Masatoshi Nei. 1993. "Estimation of the Number of Nucleotide Substitutions in the Control Region of Mitochondrial DNA in Humans and Chimpanzees." _Molecular Biology and Evolution_ 10(3):512-526. https://doi.org/10.1093/oxfordjournals.molbev.a040023
