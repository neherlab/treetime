# Maintain indexed interval composition through tree edits

A [shared index](N-sparse-composition-snapshot.md) must follow the sparse sequence history after every accepted edit. Start with full refresh before indexed reads of a changed trial. Preserve the existing edit-time reader inside [MoveBatch](../../packages/treetime/src/partition/marginal/sparse/regraft.rs).

> [!IMPORTANT]
> **Investigation required.** Measure full index rebuild time and peak retained versions per trial. Compare with [incremental refresh](../proposals/sparse-composition-index.md#incremental-refresh) over identical accepted and rejected batches. Record the nodes and ranges actually visited on both old and new paths.

Check changed source selection below a gapped root, inherited unknowns, parent suppression, local parsimony edits, reused edge keys, rerooting and partition-specific paths. Compare all modes with a fresh build after each test edit, including rejected trials. Equal totals alone cannot justify stopping. Leave edits without coverage on full refresh.
