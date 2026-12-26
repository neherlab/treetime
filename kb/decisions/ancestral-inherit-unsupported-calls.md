# Inherit the parent call where descendants provide no evidence

**Status** — Implemented in v1, pending maintainer approval.

At a site with no evidence in a subtree, dense and sparse marginal reconstruction copy the parent's reported call into an internal node or imputed tip. This includes a sampled parent call, an ambiguity code or an inherited gap. A root without evidence reports the alphabet's unknown symbol. Without imputation, tips retain their observed symbols. A [resolved insertion](ancestral-insertion-origins.md) starts a new component with its own prior.

## Rationale and sampling limitation

This reporting convention avoids introducing apparent changes supported only by missing observations. It gives both representations the same output rule. Earlier implementations disagreed at unsupported sites. Drawing independently from a propagated marginal also discarded the dependence on the sampled parent.

For a present residue with sampled parent state $i$ and no descendant evidence, an exact conditional draw would choose $j$ with transition probability $P_{ij}(t)$, using parent-to-child notation. Copying $i$ uses the $t → 0$ limit. It makes the reported child deterministic given the parent and understates variation, especially along long branches or long chains without evidence. Sampled sequences should therefore not be interpreted as exact joint samples of substitution histories.

The approximation applies to output only. An unknown observation supplies a neutral likelihood factor. A numerical posterior requested in a test can still differ from the parent's posterior after propagation. Unsupported calls consume no random draws, so the same seed can also yield different subsequent calls compared with earlier versions.

See [call inheritance and sampling order](../../packages/treetime/src/partition/marginal/sequences.rs), [dense and sparse sampling](../../packages/treetime/src/partition/marginal/reconstruction.rs) and [unknown-state tests](../../packages/treetime/src/ancestral/__tests__/test_internal_unknown_states.rs).
