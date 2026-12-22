# A FASTA character outside the alphabet stops the run, while v0 reads it as missing data

When a character has no profile, v0 assigns it equal likelihood in every state and writes a warning (`extend_profile()`, [packages/legacy/treetime/treetime/seq_utils.py#L126](../../packages/legacy/treetime/treetime/seq_utils.py#L126)). v1 stops at the first such character with an error that names the character, the sequence, and the accepted characters (`fn append_sequence_line()`, [packages/treetime-io/src/fasta.rs#L141-L170](../../packages/treetime-io/src/fasta.rs#L141-L170)).

For nucleotide input, distinguish two cases. v0 [already assigns `X` a flat profile](../../packages/legacy/treetime/treetime/seq_utils.py#L28-L36), so it needs no warning for `X`. An unlisted character goes through [the profile extension](../../packages/legacy/treetime/treetime/treeanc.py#L443) and triggers the warning. The [v1 nucleotide alphabet](../../packages/treetime/src/alphabet/alphabet.rs#L47-L68) excludes `X` as well as unlisted characters.

> [!IMPORTANT]
> **Decision required.** How v1 treats a character outside the alphabet:
>
> - Read it as missing data with a warning that names the characters, as v0 does
> - Keep the error, and record the difference from v0. The error can expose a wrong alphabet, such as a protein alignment read as nucleotides

## Related files

- [kb/features/alphabet.md](../features/alphabet.md)
