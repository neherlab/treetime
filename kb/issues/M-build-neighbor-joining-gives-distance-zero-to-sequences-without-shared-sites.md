# Neighbor joining gives distance zero to sequences without a shared site

`native-nj` computes the Jukes-Cantor distance of two sequences from their differences over the sites where both have an observed state. When two sequences share no such site, the count of compared sites is forced to 1 and the count of differences is 0, so the distance is 0 as for identical sequences. The join order also depends on the distance sums of both sequences (`fn Joining.q()`).

Example: `AAANNN` and `NNNCCC` share no site and get distance 0.

## Location

- `fn jc_distances()`: [`packages/treetime/src/build/nj.rs`](../../packages/treetime/src/build/nj.rs), `compared = length.saturating_sub(n_missing_in_either).max(1)`
- `fn Query.distance()`: [`packages/treetime/src/build/query.rs`](../../packages/treetime/src/build/query.rs), which skips the positions where either sequence is missing

## Impact

Partial genomes that cover different regions (amplicon dropouts, tiled sequencing, concatenated loci with a missing locus) can become sister taxa in the starting tree. SPR refinement may leave such joins in place.

## Fix direction

> [!IMPORTANT]
> **Decision required.** With no shared observation the distance is unknown. Options include the largest finite distance of the matrix or the distance through a third sequence that overlaps both.

Check the distance and the starting tree on at least four sequences, including a pair without a shared site and a known sister of one member of the pair.
