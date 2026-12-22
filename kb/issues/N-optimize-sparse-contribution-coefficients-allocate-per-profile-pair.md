# Sparse branch-length coefficients allocate per profile pair

[get_coefficients](../../packages/treetime/src/partition/optimize/sparse.rs) computes two matrix-vector products for each [profile pair](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs). Each product allocates an ndarray buffer. `GroupedSiteContributions::add` combines identical coefficient vectors after both products have been computed. This reduces the number of stored entries while leaving the temporary allocations in place.

On `rsv/a/500`, sparse `timetree` with one thread, these allocations are 0.82 M of the 6.33 M allocations of the whole run (13 %), measured with the heap-profiling build on `rust` at `d88dc18f`.

> [!IMPORTANT]
> **Investigation required.** Repeat the allocation profile on the current grouped implementation before estimating the saving.

## Fix direction

Keep the coefficients inline, as the sparse marginal messages keep their profiles (`type SiteProfile` in [packages/treetime/src/partition/storage/sparse.rs](../../packages/treetime/src/partition/storage/sparse.rs)), and write both products into inline buffers with `ndarray::linalg::general_mat_vec_mul`. Keep the evaluation order of each coefficient (one BLAS matrix-vector product per factor, then the elementwise product), so branch lengths stay byte-identical.
