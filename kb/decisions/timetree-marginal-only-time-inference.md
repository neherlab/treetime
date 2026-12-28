# Timetree infers node times by marginal inference only

## Deviation

v1 infers node times only by marginal inference: sum-product message passing over the tree, with the posterior median for a non-leaf root and the marginal peak for other nodes. Except for exact dates, a child cannot precede its latest parent. v0 infers node times jointly by default (the jointly most likely times) and uses marginal inference only on request. v1 has no joint time inference, and none is planned.

## v0 behavior

- The CLI default is `--time-marginal false` ([packages/legacy/treetime/treetime/argument_parser.py#L258-L265](../../packages/legacy/treetime/treetime/argument_parser.py#L258-L265)): "For 'false' or 'never', TreeTime uses the jointly most likely values for the divergence times"
- `never`, `only-final` and `confidence-only` run joint time inference in every round ([packages/legacy/treetime/treetime/treetime.py#L218-L222](../../packages/legacy/treetime/treetime/treetime.py#L218-L222)); `make_time_tree` calls `_ml_t_joint` unless marginal inference is requested ([packages/legacy/treetime/treetime/clock_tree.py#L420-L423](../../packages/legacy/treetime/treetime/clock_tree.py#L420-L423))
- `only-final` and `confidence-only` add one final marginal round after the loop ([packages/legacy/treetime/treetime/treetime.py#L390-L396](../../packages/legacy/treetime/treetime/treetime.py#L390-L396)). That round fits the clock (keeping a supplied rate fixed) and overwrites the dates with the marginal peaks

## v1 behavior

- `run_timetree` runs the backward and forward sum-product passes in every round ([packages/treetime/src/timetree/inference/forward_pass.rs](../../packages/treetime/src/timetree/inference/forward_pass.rs), [packages/treetime/src/timetree/inference/backward_pass.rs](../../packages/treetime/src/timetree/inference/backward_pass.rs)), with or without `--confidence`
- The final marginal round runs with and without `--confidence`. The flag requests date intervals. The [v0 argument handler](../../packages/app-cli/src/cli/v0_args.rs) stops on `--time-marginal false` and `never`, because they request joint dating, which TreeTime 1 does not have, and tells the user to leave out `--time-marginal` to get marginal dates; it directs other values to `--confidence`

## Rationale

v1 keeps one time-inference engine. The sum-product passes also produce the posterior distribution of every node time, which confidence-interval extraction reads, so the marginal engine is needed in every configuration. Joint inference would be a second engine (max-product passes with a traceback) that serves only the default dates.

## Consequences

- Default `timetree` dates can differ from v0, because v0's default is joint inference. Comparisons with v0 use `--time-marginal always` on the v0 side
- Inputs exist where v0's default succeeds and marginal inference fails. On `data/mpox/clade-ii/20` with a fixed clock rate of 0.5 (about 5000 times a realistic mpox rate) and one iteration, v0's default finishes, and v0 with `--time-marginal always` fails with "Unexpected behavior detected in multiply function when determining peak of function with y-values '[]'". v1 also failed in that comparison
- [kb/decisions/ancestral-joint-reconstruction-removed.md](ancestral-joint-reconstruction-removed.md) covers joint ancestral sequence reconstruction; this entry covers node times
