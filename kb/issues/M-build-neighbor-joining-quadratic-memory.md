# Neighbor-joining start of the tree builder needs the full distance matrix

The tree builder's distance start computes and stores all pairwise Jukes-Cantor distances before it joins. At fixed sequence length, matrix construction time and memory are $O(n^2)$: about 0.8 GB at $10^4$ samples and 80 GB at $10^5$.

The prototype report estimates the join search with top hits ($m \approx \sqrt n$, FastTree's heuristic) at $O(n^3/m)$. The prototype matched the Fitch scores of exact neighbor joining on `lassa/L/500` and `dengue/2000`. The prototype took 17 s on the dataset labeled `sc2/4500` ([kb/reports/feat-tree-infer-prototype.md](../reports/feat-tree-infer-prototype.md#fast-and-local-neighbor-joining)).

## Location

- `fn jc_distances()`: [`packages/treetime/src/build/nj.rs#L17-L43`](../../packages/treetime/src/build/nj.rs#L17-L43), which fills the full $n \times n$ matrix
- `fn neighbor_joining()` in the same file, which updates that matrix in place

## Impact

The maximum sample count depends on the available memory and the maximum allocation size.

## Fix

> [!IMPORTANT]
> **Decision required.** Options to reduce memory from [kb/proposals/native-parsimony-tree-builder.md](../proposals/native-parsimony-tree-builder.md), axis B2:

- Profiles of joined nodes instead of a matrix, as in FastTree: $O(n \sqrt n)$ memory
- Neighbor joining on a subsample, then placement of the remaining samples. Untested

Any replacement needs a test against the current implementation on an additive metric, where neighbor joining recovers the true tree.

## Size check and duplicate work

- Nothing checks the number of samples before the allocation: a build that cannot fit reads the alignment, encodes every sample, and then fails on the allocation of $8n^2$ bytes. On wasm32 the matrix alone reaches 2 GiB at 16,384 samples, beyond the `isize::MAX` byte limit of a single `Vec`. A check of $8n^2$ against the available memory before the build gives the error at once, with the needed size
- `fn jc_distances()` computes both $(i, j)$ and $(j, i)$, twice the work of the symmetric half
