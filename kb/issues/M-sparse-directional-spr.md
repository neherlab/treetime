# Check SPR and reconstruction with directional endpoints

Rebuild the walk of [likelihood SPR refinement](../proposals/likelihood-spr-refinement.md) on the [directional endpoints](../proposals/sparse-directional-edge-messages.md). Walk in both directions, including attachments inside unobserved subtrees. Compare stay, split and endpoint scores with full propagation and dense rebuilds within 1e-9 on small fixtures with folding off. Verify physical lengths across split partitions and check predicted gains against fresh rebuilds.

Check emitted sequences, mutations and indel payloads against the same history and output masks. Keep walking after any proposed propagation stop and compare the winning placements with exhaustive traversal. Before production integration review the [storage measurements](M-sparse-directional-storage.md). The [removed walk](../algo/sparse-regraft-walk.md) lists the gaps it had.
