# Sparse profiles allocate for alphabets above four states

Sparse marginal messages keep each site profile and each fixed profile inline in a `SmallVec` with the capacity `INLINE_STATES = 4` (`const INLINE_STATES` [packages/treetime/src/partition/storage/sparse.rs#L19](../../packages/treetime/src/partition/storage/sparse.rs#L19), `type SiteProfile` [packages/treetime/src/partition/storage/sparse.rs#L400](../../packages/treetime/src/partition/storage/sparse.rs#L400)), the canonical state count of the nucleotide alphabet. With an amino-acid alphabet (20 or 21 states), every profile exceeds the inline capacity and `SmallVec` moves it to the heap. Each variable site and each fixed state of a message then takes one allocation, and the list of fixed profiles (`struct FixedProfiles` [packages/treetime/src/partition/storage/sparse.rs#L330-L332](../../packages/treetime/src/partition/storage/sparse.rs#L330-L332), inline capacity of 4 entries) also allocates when it contains more than four entries.

A larger inline capacity is not a remedy: a capacity of 20 reserves space for 16 extra `f64` values per nucleotide profile.

> [!IMPORTANT]
> **Decision required.** Two designs keep the allocation count independent of the alphabet size:
>
> - One profile buffer per message, sized from the alphabet: the entries refer to rows of one `Vec<f64>`, so a message takes 2 to 3 allocations for any alphabet
> - Kernels generic over the state count, with the inline capacity chosen per alphabet where a command selects its alphabet

> [!IMPORTANT]
> **Investigation required.** The cost is not measured. Measure allocation counts and run time of sparse `ancestral` with the amino-acid alphabet on the larger protein alignments in `data/rsv/a/2000/translations/` or `data/mpox/clade-ii/2000/translations/` before choosing a design.
