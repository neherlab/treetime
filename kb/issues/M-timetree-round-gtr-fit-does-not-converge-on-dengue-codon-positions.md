# The GTR fit of the timetree rounds does not converge on dengue codon positions

The model update of each `timetree` round fits W and π of the `infer` partitions on the expected transition counts of the marginal reconstruction ([kb/decisions/timetree-model-update-in-each-round.md](../decisions/timetree-model-update-in-each-round.md#steps-of-the-model-update)). On `data/dengue/2000` with `--partition-by codon-positions`, this fit logs "When inferring GTR parameters: The iterative scheme has not converged." in every round: the largest change of π is still above `dp = 1e-5` after the 40 iterations of `InferGtrOptions` ([packages/treetime/src/gtr/infer_gtr/common.rs#L76](../../packages/treetime/src/gtr/infer_gtr/common.rs#L76), warning at [#L133-L143](../../packages/treetime/src/gtr/infer_gtr/common.rs#L133-L143)). The round then uses the W and π of the last iteration.

## Evidence

`treetime timetree --config data/dengue/2000/timetree.yaml --annotation data/dengue/2000/annotation.gff3 --partition-by codon-positions --branch-length-mode marginal --max-iter 10 --seed 42`:

| Run                                                   | Warnings in 10 rounds |
| ----------------------------------------------------- | --------------------- |
| dengue, codon positions                               | 10                    |
| dengue, codon positions, `--gamma-categories 4`       | 10                    |
| `data/flu/h3n2/200`, `data/ebola/362` (one partition) | 0                     |

The first fit of the same runs, from Fitch counts before the rounds, converges. Between the first fit and the last round, W of cp3 changes by up to 9.6 % without gamma and by up to 32 % (cp2) with gamma, so it is not known how much of the change comes from an unfinished fit.

> [!IMPORTANT]
> **Investigation required.** Whether the fixed point converges slowly or cycles on these counts. Record the largest change of π per iteration on the expected counts of one round of the dengue run, with the 40 iterations of the default and with 400, and compare W and π of both.

## Related

- [N-gtr-inference-non-convergence-not-reported-to-callers.md](N-gtr-inference-non-convergence-not-reported-to-callers.md): the caller cannot read the non-convergence from the result

## Validation

The dengue runs above log no non-convergence warning, or the fit reports its state to the round and the run record names it.
