# Embedding substitution and clock models in tree output formats

## Motivation

TreeTime infers a GTR substitution model and a molecular-clock model alongside the tree. The analysis commands write these to sidecar files (`--output-model`, `--output-clock-model`). Some tree formats can carry model parameters inline, which would make a single output file self-contained for downstream tools.

The graph-backed output path (Auspice v2, UShER MAT) currently carries only per-node and per-branch data plus minimal graph-level metadata. It does not embed the GTR or clock model.

## Options

> [!IMPORTANT]
> **Investigation required.** Check the Auspice v2 schema, the fields that augur exports, and the UShER MAT protobuf at pinned revisions. Determine whether any of them support explicit model parameters. Node dates alone do not encode the fitted clock model.

## Recommendation (open)

Keep models in sidecar files (current behavior) until a concrete downstream need justifies embedding. If embedding is pursued, define a documented schema, and never diverge from augur's auspice output for the auspice path.

## Non-goals

This proposal does not change current sidecar output. It records that inline model embedding is absent from graph-backed tree output.
