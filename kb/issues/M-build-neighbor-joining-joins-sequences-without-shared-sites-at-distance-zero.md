# Neighbor joining gives distance zero to sequences without a shared site

`native-nj` computes the Jukes-Cantor distance of two sequences from their differences over the sites where both have a nucleotide. When two sequences share no such site, the count of compared sites is forced to 1 and the count of differences is 0, so the distance is 0 and the two sequences count as identical. Neighbor joining then joins them first.

Example: `AAANNN` and `NNNCCC` share no site and get distance 0.

## Location

- `fn jc_distances()`: [`packages/treetime/src/build/nj.rs`](../../packages/treetime/src/build/nj.rs), `compared = length.saturating_sub(n_missing_in_either).max(1)`
- `fn Query.distance()`: [`packages/treetime/src/build/query.rs`](../../packages/treetime/src/build/query.rs), which skips the positions where either sequence is missing

## Impact

Partial genomes that cover different regions (amplicon dropouts, tiled sequencing, concatenated loci with a missing locus) are joined as sister taxa in the starting tree. The SPR refinement repairs such joins only within its local moves.

## Fix direction

Treat a pair without a shared site as a pair with an unknown distance, not a distance of zero: for example the largest finite distance of the matrix, or the distance through a third sequence that overlaps both. The test is a pair of sequences without a shared site whose true sister is a third sequence.
