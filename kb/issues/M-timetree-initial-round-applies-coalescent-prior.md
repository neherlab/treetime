# Timetree applies the coalescent prior before the refinement loop

When a coalescent model is set, v1 initially infers the node times under the mean-field prior. It seeds the prior from Gaussian node marginals when available and from a prior-free pass otherwise (`fn infer_initial_lineages()` in [packages/treetime/src/timetree/init.rs](../../packages/treetime/src/timetree/init.rs)). v0's initial time tree runs without any coalescent prior, because the merger model is only set inside the loop ([packages/legacy/treetime/treetime/treetime.py#L270](../../packages/legacy/treetime/treetime/treetime.py#L270), [packages/legacy/treetime/treetime/treetime.py#L1056](../../packages/legacy/treetime/treetime/treetime.py#L1056)).

[kb/decisions/timetree-frozen-lineage-counts-for-coalescent-prior.md](../decisions/timetree-frozen-lineage-counts-for-coalescent-prior.md) describes how the initial pass under the prior seeds the frozen counts. It does not explain the difference from v0 in when the prior is first applied.

## Impact

With any `--coalescent` prior (a fixed time scale, `opt` or `skyline`), the dates entering the first refinement round already include the prior, unlike v0.

[kb/proposals/timetree-coalescent-prior-and-clock-rate-streamlining.md](../proposals/timetree-coalescent-prior-and-clock-rate-streamlining.md#effect-of-the-initial-prior) compares how the two starting points affect the inferred dates.

> [!IMPORTANT]
> **Decision required.** Should the initial time tree use the prior, or follow v0 and first apply the prior in the refinement loop? Record the reason for the choice and compare the effect on root dates at low temporal signal.
