# Timetree does not write the v0 sequence-evolution model text file

TreeTime v0 writes `sequence_evolution_model.txt` when it infers the model. v1 writes `timetree.model.json`. [kb/decisions/model-document-reuse.md](../decisions/model-document-reuse.md) describes how `ancestral --model-file` reuses the JSON model.

> [!IMPORTANT]
> **Decision required.** Keep JSON alone or also provide the v0 text output for workflows that read it. JSON supports model reuse but a v0 text reader cannot read it.

Locations: v0 writes the text file in `packages/legacy/treetime/treetime/wrappers.py#L512` (with the tree suffix) and `packages/legacy/treetime/treetime/wrappers.py#L635`; v1 writes the model through `fn write_gtr_output()` [packages/app-commands/src/commands/shared/gtr_output.rs#L35](../../packages/app-commands/src/commands/shared/gtr_output.rs#L35).

## Proposed implementation plan

1. Compare the content: list the fields of v0 `sequence_evolution_model.txt` (the `str()` of the GTR model, the substitution rate, equilibrium frequencies and rate matrices) against the fields of v1 `model.json`, and search the augur and nextstrain clones in `.repos/` for readers of the text file
2. Check which v0 fields can be derived from each partition model and which are absent
3. If text output is approved, add a writer of `sequence_evolution_model.txt` next to `fn write_gtr_output()` that renders the same model value in the v0 layout, and call it from the `timetree` output path. Test it in `packages/app-commands/src/commands/shared/__tests__/test_gtr_output.rs` with the text that v0 writes for the same model parameters as the oracle (an `indoc!` literal from a v0 run on `data/flu/h3n2/20`)
4. Validate with `just r treetime timetree` on `data/flu/h3n2/20` and a diff against the v0 file for the same model parameters
