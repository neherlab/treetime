# Sequence Primitives

- [x] AsciiChar (validated u8, type-safe character)
- [x] Seq (Vec\<AsciiChar\> with string-like operations, concatenation, repetition)
- [x] BitSet128/StateSet (u128 bitfield for character sets, set operations)
- [x] Sub (substitution mutation: pos + ref + qry, invertible, parseable)
- [x] InDel (insertion/deletion: range + seq + direction, invertible)
- [x] Composition (character frequency tracking with mutation updates)
- [x] Character range detection (`fn find_letter_ranges()` and `fn find_letter_ranges_by()` in [packages/treetime/src/seq/find_char_ranges.rs](../../packages/treetime/src/seq/find_char_ranges.rs)): contiguous ranges of gaps and unknowns
- [x] root_to_node_divergences (root-to-node divergence calculation, `clock/divergence.rs`)
