# A z-score clock filter from the Gaussian timetree

## Motivation

v1 flags clock outliers with one rule: the global IQD fence on the root-to-tip residual
([kb/algo/clock.md](../algo/clock.md), "IQD Outlier Detection"). v0 has two, selected with
`--clock-filter-method`: `residual`, which v1 ports, and `local`, which v1 does not
([kb/features/clock.md#L49](../features/clock.md#L49), [kb/algo/unimplemented.md#L36](../algo/unimplemented.md#L36)).
`--clock-filter-method` is rejected by the v0 compatibility layer
([packages/app-cli/src/cli/v0_args.rs#L119](../../packages/app-cli/src/cli/v0_args.rs#L119)).

The global fence has two known weaknesses, both structural rather than incidental:

- **It judges every tip on the same absolute scale.** The deviation is the raw residual
  `date * rate + intercept - div` (`fn clock_deviation()`
  [packages/treetime/src/clock/clock_model.rs#L183](../../packages/treetime/src/clock/clock_model.rs#L183)),
  and the IQD of that distribution is the only normalizer. A tip on a long, isolated branch has a large residual
  because the tree constrains it weakly, and is flagged for it. A tip inside a dense, well-dated clade needs a very
  large residual to cross the same fence, although that is where a wrong date annotation is most visible.
- **One fit, one pass.** The filter runs once, in the pre-loop, against the post-reroot clock fit
  (`run_pre_loop()` [packages/treetime/src/timetree/pre_loop.rs#L46](../../packages/treetime/src/timetree/pre_loop.rs#L46)).
  The rate it judges against is not the rate the run ends with, and the fit it judges against was computed with the
  outliers still in it.

This proposal describes a second rule that fixes both, and observes that **v1 already computes the statistic it needs
and discards it**. It approves nothing.

## What the three estimators compare a tip against

| | predicted tip time | scale of the z | per-tip variance |
|---|---|---|---|
| v1 `residual` (IQD) | regression line at the tip's divergence | IQD of all residuals | no |
| v0 `local` | `tau` from a parent/child precision-weighted pass | `np.std(dev)` over exact-date tips | no |
| proposed | Gaussian cavity message at the tip | model variance of that message | **yes** |

v0's `local_filter` is often described as a z-score filter, and it is, but its `z_scale` is a single number for the
whole tree (`calculate_node_timings()` returns `np.std(dev)`,
[packages/legacy/treetime/treetime/clock_filter_methods.py#L156](../../packages/legacy/treetime/treetime/clock_filter_methods.py#L156)).
Its improvement over `residual` is the *predictor* — a local tree-based time rather than a global regression line — not
the *scale*. The proposal here keeps that improvement and adds the per-tip scale, which neither v0 method has.

## The statistic is already computed

`GaussianTree` ([packages/treetime/src/clock/gaussian.rs](../../packages/treetime/src/clock/gaussian.rs)) runs an exact
linear-Gaussian belief propagation in which a node's time is `s - r/eta` with variance `w/eta²`, where `eta` is the
inverse-rate coordinate and `nu = b·L + 1` is the expected substitution count on a branch.

Three facts about the implementation, in order:

1. **A leaf's own date never enters its own node total.** `backward()` gives every leaf `Below::default()`, so
   `below[leaf].down` is `None`
   ([gaussian.rs#L179](../../packages/treetime/src/clock/gaussian.rs#L179)). The date enters only as `up[edge]`, the
   message toward the parent.
2. **`forward()` subtracts that message back off**: `parent_total.minus(own_up).message().map(|m| m.toward_child(nu))`
   ([gaussian.rs#L224](../../packages/treetime/src/clock/gaussian.rs#L224)). This is the standard cavity recursion, and
   on a tree it is exact: `total(parent)` was itself formed from an outside message that already excludes the parent's
   subtree, so subtracting the child's up message removes that tip's evidence from the whole tree, not only from its
   parent.
3. Therefore `total[leaf]` is the **leave-one-out predictive distribution of that leaf's time**, for every leaf, dated
   or not, excluded or not. Mean `s - r/eta`, variance `w/eta²`.

The only reason it is invisible is one filter in `GaussianTree::clock()`:

```rust
.nodes_without_tip_date.iter().filter_map(...)
```

([gaussian.rs#L111-L139](../../packages/treetime/src/clock/gaussian.rs#L111-L139)). Dated tips are dropped from `node_times`
before anything sees them. For tips that are already excluded, the predicted date is emitted today and consumed only by
the coalescent seed (`gaussian_seed()`
[packages/treetime/src/timetree/init.rs#L146](../../packages/treetime/src/timetree/init.rs#L146)).

The z-score of a dated tip is then

$$z = \frac{t_{\text{given}} - (s - r/\eta)}{\sqrt{w}/\eta}$$

with no extra pass over the tree: the backward and forward scans that produce it already run on every
`timetree_gaussian_clock()` call.

> [!IMPORTANT]
> **Investigation required.** Facts 1-3 are a reading of the code and a derivation, not a measurement. Before anything
> is built on them, verify numerically on a hand-made tree that the leaf total of a run including tip X equals the leaf
> marginal of a run excluding X, at matched `eta`. Removing a tip changes `substitutions` and `events` and so changes
> `eta` at a fixed `mu` ([gaussian.rs#L150](../../packages/treetime/src/clock/gaussian.rs#L150)); the comparison must be
> made on the message parameters `(s, r, w)`, which depend only on the tip dates and the branch lengths, and not on the
> derived mean and standard deviation.

## Design axes

### A. The rate is not held out

`eta` is derived from `a`, `b` and `kappa`, which are accumulated over all tips including the one being scored
([gaussian.rs#L141](../../packages/treetime/src/clock/gaussian.rs#L141)). The prediction is therefore leave-one-out in
the *messages* but not in the *rate*: a single badly dated tip bends the line toward itself and shrinks its own z. On
trees of a few thousand tips the effect is negligible; on small trees it is not.

The remedy also fixes the second weakness in the Motivation: flag, refit the rate excluding the flagged set, re-score,
and stop when the flagged set is stable or after a small iteration cap. This gives the filter a defensible iteration
rule, which the one-shot IQD filter lacks. The cost is one extra `GaussianTree` construction per iteration.

### B. Calibration, and why `clock` may not need a sequence length

The variance `w/eta²` is a *model* variance: Poisson counting noise on substitutions. Real data are overdispersed, so
the raw z's will not have unit scale, and a fixed threshold would mean different things on different datasets.

Estimate a single dispersion factor from the z's themselves — a robust scale such as
$\hat\sigma = \operatorname{median}|z| / 0.6745$ — and threshold on $z / \hat\sigma$. This keeps the per-tip
*weighting*, which is the whole benefit, and drops only the absolute calibration, which was never trustworthy.

It also makes the statistic nearly free of `L`. Mis-specifying the sequence length by a factor $k$ scales
$\nu \to k\nu$ and $\eta \to k\eta$ (up to the `+1` pseudocount), so the predicted mean $s - r/\eta$ is unchanged and the
standard deviation $\sqrt{w}/\eta$ scales as $1/\sqrt{k}$. Every z inflates by the same $\sqrt{k}$, which the robust
rescaling removes.

This matters because **`treetime clock` has no sequence length**: `ClockInput` carries a graph, names, dates and branch
lengths ([packages/treetime/src/clock/pipeline.rs#L76](../../packages/treetime/src/clock/pipeline.rs#L76)), `ClockArgs`
has neither `--alignment` nor `--sequence-length`, and that is exactly what blocks the Gaussian rate uncertainty there
([kb/issues/M-clock-command-reports-no-rate-uncertainty.md](../issues/M-clock-command-reports-no-rate-uncertainty.md)).
With the rescaling, the z-score filter can run in `clock` on an arbitrary fixed `L`. Without it, `clock` needs a new
flag, and the two commands would disagree on which tips they flag.

The approximation breaks where $b \cdot L \lesssim 1$ — terminal branches with no mutations. v0 handles exactly this
case by marking such tips `skip` (`collect_node_info()`
[packages/legacy/treetime/treetime/clock_filter_methods.py#L195-L196](../../packages/legacy/treetime/treetime/clock_filter_methods.py#L195-L196)).

### C. Which tips can be scored

Three groups fall out of the method rather than out of a rule:

- A tip whose cavity message has no information yields `message() == None`
  ([gaussian.rs#L13](../../packages/treetime/src/clock/gaussian.rs#L13), `MIN_PRECISION`) and cannot be scored. This
  covers the children of the root, which both v0 filters skip explicitly with the comment "typically a problem with root
  choice that will be fixed anyway" (`flag_outliers()`
  [packages/legacy/treetime/treetime/clock_filter_methods.py#L90](../../packages/legacy/treetime/treetime/clock_filter_methods.py#L90)),
  and which v1 skips with `!root_children.contains(key)`
  ([packages/treetime/src/clock/clock_filter.rs#L63](../../packages/treetime/src/clock/clock_filter.rs#L63)). Whether
  the carve-out can then be deleted is an open question: it is not obvious that every root child loses its message, and
  a cherry at the root may well retain one.
- A tip with an uncertain date: v0 scores both bounds and flags only when both lie on the same side and the nearer one
  exceeds the threshold ([clock_filter_methods.py#L98-L103](../../packages/legacy/treetime/treetime/clock_filter_methods.py#L98-L103)).
  v1's IQD filter collapses the range to its mean
  ([kb/issues/M-clock-date-interval-collapsed-to-mean.md](../issues/M-clock-date-interval-collapsed-to-mean.md)); the
  Gaussian filter can do better at no cost, and should.
- An undated tip is not scored, and is already a bad branch for a different reason (`bad_leaves()`
  [packages/treetime/src/timetree/inference/bad_branches.rs#L11](../../packages/treetime/src/timetree/inference/bad_branches.rs#L11)).

### D. Composition with the IQD filter, and the CLI surface

`--clock-filter` is a number whose meaning is the IQD multiple, documented against
`augur refine --clock-filter-iqd`, default 4.0
([packages/app-commands/src/commands/shared/clock_filter.rs#L33](../../packages/app-commands/src/commands/shared/clock_filter.rs#L33)).
In v0 the same number silently becomes a z threshold when `--clock-filter-method=local` is given, which is a trap worth
not reproducing. Options for the surface are in the decision block below.

Whatever the surface, both rules write into the same `outliers: BTreeSet<GraphNodeKey>`, and everything downstream is
unchanged: `report_outliers()`
([packages/treetime/src/timetree/optimization/outliers.rs#L18](../../packages/treetime/src/timetree/optimization/outliers.rs#L18))
already prints a per-tip table of name, given date, apparent date and residual, which gains a z column;
`--prune-filtered-tips` needs no change.

### E. Diagnosis labels

v0's `local_filter` labels each outlier `date_too_early`, `date_too_late`, or `excess_mutations`, by comparing the date
gap to the parent against the mutation count divided by the rate
([clock_filter_methods.py#L74-L85](../../packages/legacy/treetime/treetime/clock_filter_methods.py#L74-L85)). The same
three cases are available from the sign of z and the terminal `nu`, and are worth more to a user than the number itself:
they separate a mis-annotated date from a contaminated or recombinant sequence. This is parity work, not new design.

### F. The output contract

The exported `excluded` set is `outliers ∪ bad_branches`
([packages/app-commands/src/commands/timetree/run.rs#L385](../../packages/app-commands/src/commands/timetree/run.rs#L385)),
so the Auspice `bad_branch` coloring and the excluded-sample count already conflate "clock outlier", "no date", and
"internal node above only bad tips". Adding a second outlier rule makes that conflation worse: a reader of the output
files, as opposed to the log, cannot tell which rule flagged a tip. If both rules can run, the per-tip reason belongs in
the node data.

> [!IMPORTANT]
> **Decision required.** Four choices, none of them taken here.
>
> - **The CLI surface.** (a) `--clock-filter-method={residual,local}` as in v0, with `--clock-filter` changing meaning
>   between them; (b) a separate `--clock-filter-z <N>` with its own default, so the two numbers never share a name;
>   (c) z only, replacing the IQD rule, which breaks the documented `augur refine --clock-filter-iqd` correspondence of
>   `--clock-filter`.
> - **Composition**, if both can run: union (flag if either rule flags), intersection (flag only if both do), or
>   mutually exclusive.
> - **Calibration.** Robust rescaling of the z's (axis B), which lets `clock` run without a sequence length, against an
>   uncalibrated model z plus a new `--sequence-length` flag for `clock`, which would also resolve
>   [M-clock-command-reports-no-rate-uncertainty](../issues/M-clock-command-reports-no-rate-uncertainty.md) and keeps a
>   z that means what it says.
> - **Iteration.** One pass at the pre-loop rate, as the IQD filter does, against refit-and-rescore to a fixed point
>   (axis A).
>
> Evidence: the v0 and v1 locations above. No measurement of either rule's flagged set exists yet; see the validation
> plan.

## Proposed implementation plan

1. Settle the Investigation block above: a unit test in `packages/treetime/src/clock/__tests__/` on a hand-made tree,
   asserting the cavity identity on `(s, r, w)`. If it fails, the rest of this proposal is void.
2. Measure before building. On `data/sc2/4500`, `data/ebola/362`, `data/mpox/clade-ii/1000` and `data/flu/h3n2/200` —
   the datasets of
   [M-clock-filter-outlier-clade-dated-after-the-samples](../issues/M-clock-filter-outlier-clade-dated-after-the-samples.md),
   which records the IQD filter's flagged counts — dump the per-tip z alongside the existing residual and compare the
   two flagged sets at matched counts. The question to answer first is whether the two rules disagree enough to be
   worth two rules.
3. Surface the statistic: drop the `nodes_without_tip_date` filter in `GaussianTree::clock()` and return a per-tip
   predictive in `GaussianClock`. This is the whole numerical change.
4. Implement the threshold, the calibration and the iteration behind whichever surface the decision takes, in
   `packages/treetime/src/clock/`, reusing `ClockFilterResult` so both pipelines keep one return type.
5. Wire into `clock`: `estimate_clock_model_with_prefilter()`
   ([packages/treetime/src/clock/pipeline.rs#L95](../../packages/treetime/src/clock/pipeline.rs#L95)) needs a
   `GaussianTree`, which needs the `L` decision of axis B.
6. Diagnosis labels (axis E) and the node-data reason field (axis F).
7. `just gen` for the schemas and the CLI docs; update
   [kb/features/clock.md#L49](../features/clock.md#L49) and
   [kb/algo/unimplemented.md#L36](../algo/unimplemented.md#L36), and add the method to
   [kb/algo/clock.md](../algo/clock.md) beside "IQD Outlier Detection". A divergence from v0's `local` method — and the
   per-tip scale is one — needs a file in `kb/decisions/`.

## Validation

- The cavity identity of step 1, on a tree small enough to compute by hand.
- Scale invariance of axis B: the rescaled z's of a run at `L` and at `2L` agree to a stated tolerance on a tree with no
  zero-mutation terminal branches, and the claim is checked, not assumed, on one that has them.
- A tip given a deliberately wrong date in a dense clade is flagged at a threshold where the IQD rule does not flag it;
  a tip on a long isolated branch with a correct date is not flagged where the IQD rule flags it. These two are the
  claim of the Motivation, and if neither can be produced on real data, the proposal has no case.
- No regression of the IQD path: the flagged sets of the datasets in step 2 are unchanged when the new rule is off.

## Related

- [kb/algo/clock.md](../algo/clock.md), "IQD Outlier Detection" — the current rule, its quantile convention and the
  root-children carve-out
- [kb/algo/unimplemented.md#L36](../algo/unimplemented.md#L36) — v0's local filter, not ported
- [kb/issues/M-clock-command-reports-no-rate-uncertainty.md](../issues/M-clock-command-reports-no-rate-uncertainty.md)
  — the same missing sequence length blocks both features
- [kb/issues/M-clock-filter-outlier-clade-dated-after-the-samples.md](../issues/M-clock-filter-outlier-clade-dated-after-the-samples.md)
  — what flagging costs downstream, and the measured flagged counts
- [kb/issues/M-clock-date-interval-collapsed-to-mean.md](../issues/M-clock-date-interval-collapsed-to-mean.md) — the
  uncertain-date handling of axis C
- [kb/issues/M-clock-filter-kept-tips-differ-from-augur-refine-which-filters-without-the-clock-rate.md](../issues/M-clock-filter-kept-tips-differ-from-augur-refine-which-filters-without-the-clock-rate.md)
  — the augur correspondence that axis D must not break
