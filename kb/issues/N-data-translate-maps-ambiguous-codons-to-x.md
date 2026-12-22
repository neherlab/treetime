# `data/translate` maps every ambiguous codon to `X`

The script `data/translate`, which made the bundled peptide files (`data/rsv/a/20`, `data/rsv/a/2000` and `data/mpox/clade-ii/2000`, folder `translations/`), translates with Biopython's `forward_table.get(codon, "X")` (`data/translate`, line 105). The forward table holds only unambiguous codons, so every ambiguous codon becomes `X`, also when all its resolutions code one amino acid: `GCN` codes Ala, `ACN` codes Thr, `YTR` codes Leu. `fn _translate_codon()` (lines 100-105) maps `---` to `-`, the unambiguous stop codons to `*`, and every other codon through the forward table, so the ambiguous stop codon `TAR` also gives `X`.

The bundled peptides differ from the Nextclade translation rules at 1 tip residue of `rsv/a/20`, 464 of `rsv/a/2000` and 7,161 of `mpox/clade-ii/2000`, counted over the CDSs of each `annotation.gff3`. In every case the peptide file has `X` and the Nextclade rule gives an amino acid. Runs and tests that read these files see less tip information than a Nextclade translation of the same alignment gives.

## Fix direction

Translate with the Nextclade rules ([translate.rs#L8-L188](https://github.com/nextstrain/nextclade/blob/6190424cf8014d999fccf59d049c2c78a8bc28bb/packages/nextclade/src/translate/translate.rs#L8-L188)): an ambiguous codon whose resolutions all code one amino acid gives that amino acid; any other ambiguous or partly gapped codon gives `X`; `---` gives `-`. Regenerate the bundled peptide files, and update the tests and smoke snapshots that read them.

## Validation

`GCN`, `ACN`, `YTR` and `TAR` translate to `A`, `T`, `L` and `*`; `RAY` and `NNN` translate to `X`.

## Proposed implementation plan

1. In `data/translate`, replace `fn _translate_codon()`: expand each IUPAC nucleotide code to its set of bases (Biopython `IUPACData.ambiguous_dna_values`), translate every resolution with the standard table (stop codons as `*`), and return the one amino acid when all resolutions agree; return `-` for `---` and `X` for every other codon with a gap, an `N`-only mix that disagrees, or disagreeing resolutions. This is the rule of Nextclade `translate.rs` cited above
2. Add a self-check to the script (or a small test beside it, following how `data/` scripts are tested, if any) with the cases of "Validation" (oracle: the standard genetic code and the Nextclade rule)
3. Regenerate the `translations/` folders of `data/rsv/a/20`, `data/rsv/a/2000` and `data/mpox/clade-ii/2000` with the script, and check that the changed residues per dataset match the counts above
4. Update the consumers of the peptide files: the `translations` cases of `dev/smoke.toml` (`just smoke` with a new baseline, reviewed case by case) and the tests that read `data/rsv/a/20/translations/G.fasta.xz` through `packages/treetime/src/test_utils/alignment.rs`. Update the codon rules in the docstring of `data/translate`
5. Validate: `just test-rs`, `just smoke`, and a diff of each regenerated file that shows only `X` changed to an amino acid or `*`
