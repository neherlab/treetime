# Documentation references and source claims are not verifiable

Algorithm documents and proposals in `kb/` contain orphan references, references without backlinks, and claims about external formats without authoritative sources.

## Remaining work

- [kb/proposals/tree-format-model-embedding.md#L11-L12](../proposals/tree-format-model-embedding.md#L11-L12) leaves the support for model parameters in Auspice v2, Augur export and UShER MAT open. Check each format and link each conclusion to the relevant schema or writer at the inspected revision
- Reference entries without an inline citation (orphans): `kb/algo/ancestral.md` (`ref-2`, `ref-3`, `ref-6`), `kb/algo/mugration.md` (`ref-0`, `ref-5`, `ref-6`), `kb/algo/timetree.md` (`ref-8`, `ref-13`), `kb/proposals/config-file-multi-partition.md` (`ref-1` to `ref-7`). Each needs an inline citation where the document relies on it, or removal
- References sections without anchors for inline citations: `kb/proposals/mugration-full-reconstruction-per-iteration.md` and `kb/proposals/optimize-convergence-and-robustness.md`
- References need stable anchors and backlinks, numbered in first-citation order
- Truncated source references need full project paths or pinned permalinks

## Potential solutions

- O1. Resolve authoritative metadata and normalize citations/source links in one coordinated edit.
- O2. Repair only broken links. This leaves orphan references and unsupported external claims unverifiable.

## Recommendation

Repair metadata against authoritative sources, then normalize inline citations, reference anchors/backlinks, citation order, and full-path code references in one pass. Pinned external code links must include the exact inspected commit.

## Validation

- Resolve every DOI, URL, and local code link
- Check that each reference has at least one inline citation and each inline citation has a reference
- Verify that every pinned external path exists at the cited revision in `.repos/`, using read-only Git commands

## Related issues

- [N-doc-mathematical-notation-inconsistent.md](N-doc-mathematical-notation-inconsistent.md)
