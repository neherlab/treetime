# RAxML-NG never ends an ML search with the `rbs` topology search

This is a defect of upstream RAxML-NG 2.0.4. The RAxML-NG archives of `binarylandia/build_phylo` patch it, so the `raxml-ng` method of TreeTime runs `topology: rbs` to the end. These archives are on the `main` branch of `build_phylo` and are not yet in a published release.

## Upstream defect

`--opt-topology rbs` selects `Optimizer::optimize_topology_rbs()`, the SPR search of the rapid bootstrap. Each SPR round draws its radius from the random state of the `Optimizer` (`src/Optimizer.cpp#L693` at `c6e3e1f`, tag `2.0.4`):

```cpp
spr_params.radius_max = 5 + (unsigned int) corax_random_getint(_rstate, 11);
```

The constructor creates `_rstate` only for a rapid bootstrap search (`src/Optimizer.cpp#L15-L19`). In an ML search with `--opt-topology rbs`, `_rstate` stays `nullptr`. The trace in coraxlib `a2c8c69` shows a hang, not a crash:

- `corax_random_getint()` (`src/corax/util/random.c#L390-L399`) passes `&rstate->rdata` to `corax_random_r()`. `rdata` is the first member of `corax_random_state` (`src/corax/util/random.h#L22-L26`), so the address is `NULL` in practice
- `corax_random_r()` sets a coraxlib error on a `NULL` buffer and leaves the result unchanged (`random.c#L333`, `#L370-L372`), so `r` stays 0
- The loop `do { ... } while (r < t)` has `t = (-11u) % 11 = 4`, so it repeats forever on one CPU

The upstream program thus never ends a search with `--opt-topology rbs`. There is no upstream tree to compare the archive with.

## Archive patch

`patches/raxmlng/0010-rbs-random-state.patch` of `build_phylo` creates the random state also for `TopologyOptMethod::rapidBS`, with the seed of the rapid bootstrap (the request seed plus the worker id), and returns `TT_STATUS_OUT_OF_MEMORY` when the allocation fails. The patch keeps the ML defaults of the SPR cutoff and of the topologies kept per round; only the rapid bootstrap search sets 0.5 and 5. The doc comment of `RaxmlNgTopology::Rbs` in `packages/treetime/src/build/library_params/raxml_ng.rs` describes the upstream loop and the archive's random state.

## Remaining work

- Report the defect and the fix to RAxML-NG upstream (not submitted)
- On a version bump of RAxML-NG, check whether `Optimizer::Optimizer()` creates `_rstate` for `rapidBS`, and drop patch 0010 when it does
