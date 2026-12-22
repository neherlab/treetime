# Alphabet System

- [x] Nucleotide alphabet (A, C, G, T with gap handling)
- [x] Amino acid alphabet (20 AAs, with/without stop codon)
- [x] Gap always mapped to unknown profile (no toggle needed for nogap alphabets)
- [x] IUPAC ambiguity codes (nucleotide: R, Y, S, W, K, M, D, H, B, V, and N for the unknown base). v0 also reads `X` as an unknown base; v1 rejects it ([kb/issues/M-io-fasta-character-outside-the-alphabet-stops-the-run.md](../issues/M-io-fasta-character-outside-the-alphabet-stops-the-run.md))
- [x] Amino acid ambiguity (X, B, Z, J; v0 reads `J` as an unknown residue)
- [ ] Unknown characters read as missing data (v0 `extend_profile()` with a warning); v1 stops with an error at a character outside the alphabet ([packages/treetime-io/src/fasta.rs#L141-L170](../../packages/treetime-io/src/fasta.rs#L141-L170))
- [x] Profile maps (ambiguity code to likelihood vector, `AlphabetConfig::create_profile_map()` in [packages/treetime/src/alphabet/alphabet_config.rs](../../packages/treetime/src/alphabet/alphabet_config.rs))
- [ ] Alphabet guessing from data (v0 `guess_alphabet()`: >90% nuc threshold); v1 takes `--alphabet` (default `nuc`)
