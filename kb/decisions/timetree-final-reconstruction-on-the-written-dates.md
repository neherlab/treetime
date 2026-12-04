# Timetree reconstructs the sequences on the dates that it writes

The last marginal reconstruction of `timetree` runs on the clock branch lengths of the final dates, after the final time inference, with and without `--confidence`, and also in the segment-tree loop of `timetree --segment-trees`. The reconstructed sequences, the mutations and the partition log-likelihoods therefore belong to the dates that the run writes. The final time inference and the final reconstruction both use the substitution models of the last refinement round, and `--output-model` writes these models.

**Type**: Scientific change against v0, whose sequences belong to the dates of an earlier time inference.

**Status**: Approved on 2026-12-04.

## Rule

- **Final step** (`fn refine_final_times()`, [packages/treetime/src/timetree/pipeline.rs](../../packages/treetime/src/timetree/pipeline.rs)): after the final time inference and `fn final_clock_model()`, `fn final_marginal_round()` ([packages/treetime/src/timetree/round.rs](../../packages/treetime/src/timetree/round.rs)) sets the clock branch lengths undamped (`CLOCK_BRANCH_LENGTH_UNDAMPED`) to clock_rate * γ_e * max(Δt, 0) of the final dates at the final clock rate, and runs one marginal update on them. An edge without a clock length takes its divergence length, as in the rounds. The step is the same with and without `--confidence`. It runs in marginal mode also when no sequence output is requested, so the partition log-likelihoods always belong to the final dates; the sequences are streamed only for a requested sequence output (`TimetreeContext::streams_sequences`, [packages/treetime/src/timetree/params.rs](../../packages/treetime/src/timetree/params.rs))
- **Segment-tree loop** (`fn run_segment_timetree()`, [packages/treetime/src/timetree/segments.rs](../../packages/treetime/src/timetree/segments.rs)): after the last time inference, the loop sets the clock lengths undamped from its dates and runs one marginal update before `optimize_results()` gathers the outputs
- **Models**: the final step runs no model update. The final time inference reads the messages of the last round, whose models the model update of that round fitted ([kb/decisions/timetree-model-update-in-each-round.md](timetree-model-update-in-each-round.md)), and the final reconstruction uses the same models. The model document of the run holds them, with the final clock rate in `clock.rate` ([kb/decisions/model-document-reuse.md](model-document-reuse.md))
- **Input mode** (`--branch-length-mode input`) has no marginal reconstruction, so the step does nothing there

The divergence tree output keeps the divergence lengths of the passes before the rounds.

## Reference behavior

- **v0**: each round runs either the time inference and then the sequence reconstruction (when a coalescent prior, a relaxed clock, a polytomy resolution or `assign_gamma` asks for a new time tree), or the sequence reconstruction and then the time inference ([packages/legacy/treetime/treetime/treetime.py#L342-L349](../../packages/legacy/treetime/treetime/treetime.py#L342-L349)). In the second order, the sequences of the last round belong to the dates of the round before. The final round of the marginal time inference for confidence intervals ([packages/legacy/treetime/treetime/treetime.py#L391-L395](../../packages/legacy/treetime/treetime/treetime.py#L391-L395)) runs `make_time_tree()` only, so the sequences then belong to the dates before that round. v1 diverges

## Why

- **One set of results**: the sequences, the mutations of each branch and the log-likelihoods describe one tree with one set of dates. When they come from other dates, a mutation can sit on a branch whose written length in years gives it no time, and the reported log-likelihood belongs to no written tree
- **Reuse of the outputs**: `ancestral --model-file` with the time tree of `timetree` reproduces the `timetree` reconstruction only when that reconstruction ran on the lengths that the written tree and the written clock rate give ([kb/decisions/model-document-reuse.md](model-document-reuse.md))
- **No damping at the end**: the damping of the clock lengths stabilizes the rounds. The written dates are final, so their clock lengths enter without a blend with older lengths

## Verification

`test_final_reconstruction_log_lh_belongs_to_the_written_dates` (dense and sparse) runs the pipeline without `--confidence` on `data/flu/h3n2/20`, computes the clock lengths again from the returned node dates and clock rate, runs a marginal update of the returned models on them, and compares its log-likelihood with the partition log-likelihood of the run at `1e-10`. `test_final_reconstruction_of_segment_trees_log_lh_belongs_to_the_written_dates` does the same for the segment-tree loop. Both are in `packages/treetime/src/timetree/__tests__/test_final_reconstruction.rs`.

## Related

- [kb/decisions/timetree-model-update-in-each-round.md](timetree-model-update-in-each-round.md)
- [kb/decisions/timetree-clock-constrained-profile-propagation.md](timetree-clock-constrained-profile-propagation.md)
