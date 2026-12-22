# Full sequences remain in Fitch construction, sampled output and optional node data

## Status

The sparse marginal partition keeps only the root's sequence (`fn into_marginal_sparse()`). Its passes read node states along the path to the root (`struct PathStates`), and readers that need a whole sequence rebuild it from the edge events (`fn fitch_sequence()`); see "Node sequences" in [kb/algo/ancestral.md](../algo/ancestral.md#sparse-marginal-design). Peak resident memory of `ancestral`, release builds with the decay of freed pages off (`MALLOC_CONF=dirty_decay_ms:0,muzzy_decay_ms:0`), before the sparse storage change (`b180bf629^`) and after: `mpox/clade-ii/2000` 1976 MB and 1043 MB, `sc2/5100` 1042 MB and 712 MB, at equal run time; outputs are byte-identical.

Full sequences can still accumulate in three places:

- **The node-data output with `--node-data-sequences`**: `AncestralSeqSink` in [packages/app-commands/src/commands/ancestral/run.rs](../../packages/app-commands/src/commands/ancestral/run.rs) then collects the full sequence of every node for the per-node `sequence` field of the augur node-data JSON; about 870 MB of the 1.48 GB live at the peak of `mpox/clade-ii/2000` in a jemalloc heap profile. By default the field is left out ([kb/decisions/ancestral-node-data-without-node-sequences.md](../decisions/ancestral-node-data-without-node-sequences.md))
- **The Fitch partition from an alignment** in [passes.rs](../../packages/treetime/src/partition/fitch/passes.rs). `FitchSeqInfo::sequence` holds a sequence per node during the Fitch passes; the native builder already builds its Fitch partition without them ([N-build-library-and-multi-file-builds-buffer-the-alignment.md](N-build-library-and-multi-file-builds-buffer-the-alignment.md))
- **Sampled internal nodes**: `--sample-from-profile all` selects every internal node. The [sparse sampler](../../packages/treetime/src/partition/marginal/sparse/partition.rs#L151-L168) returns a [map of full sampled sequences](../../packages/treetime/src/partition/marginal/sequences.rs#L10-L26). This cost is separate from storing the input and collecting optional JSON fields

## Remaining work

> [!IMPORTANT]
> **Decision required.** For sampled output, should the traversal stream the sampled sequences or retain them for reuse by several outputs? Measure peak memory and require the same draws in the same order for a given seed. See [kb/proposals/sparse-reconstruction-output.md](../proposals/sparse-reconstruction-output.md#storage-and-replay-checks).

Measure each phase separately. For Fitch construction include the input alignment and vary leaf order. The [kb/proposals/sparse-reconstruction-output.md](../proposals/sparse-reconstruction-output.md) defers the more complex streaming approach until a reduction in peak memory justifies it.

For optional node data, measure the cost of buffering sequences separately from writing them and check the resulting JSON against the current output.
