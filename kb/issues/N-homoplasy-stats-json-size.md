# Homoplasy: the statistics JSON is large for big alignments

> [!IMPORTANT]
> **Decision required.** The statistics file of `treetime homoplasy` (`--output-homoplasy-stats`, `homoplasy.stats.json`) reaches hundreds of megabytes on large datasets, with most of the non-whitespace bytes in the ranked list of changes involving ambiguous characters. Options and evidence are below.

## Symptom

> [!IMPORTANT]
> **Investigation required.** Repeat the size and read-time measurements on the current code. Earlier runs of `treetime homoplasy --output-all` with default settings wrote a statistics file of:

- 0.4 MB for `data/flu/h3n2/500`
- 123 MB for `data/sc2/5100`
- 221 MB for `data/mpox/clade-ii/2000`

The ranked list of ambiguous changes (`ambiguous.all.ranked`, each entry with the name of every branch it occurs on) is 72 MB with 31,571 entries for `sc2/5100` and 97 MB with 189,389 entries for `mpox/clade-ii/2000`. The substitution lists are 0.1 to 1.3 MB, `taxa` is at most 0.65 MB, and `ambiguous.sites` has up to 188,636 rows (mpox).

Most of the ambiguous changes are the sequence ends that gap filling turns into `N` ([N-homoplasy-filled-overhangs-dominate-ambiguous-changes.md](N-homoplasy-filled-overhangs-dominate-ambiguous-changes.md)).

No TreeTime surface reads the file back: the web app does not run `homoplasy`, so only users and their scripts read it. Without whitespace, the list is 72.8 MB of the 77.3 MB of the `sc2/5100` file and 100.3 MB of the 107.9 MB of the `mpox/clade-ii/2000` file.

## Options

- O1. Keep the file as it is. It is complete
- O2. Drop the branch names from the entries of `ambiguous.all.ranked`, keeping the mutation and its multiplicity
- O3. List only ambiguous changes that occur on two or more branches, as the substitution report focuses on recurrent changes

## Proposed implementation plan

The plan stops at the open decision, and the outcome of [N-homoplasy-filled-overhangs-dominate-ambiguous-changes.md](N-homoplasy-filled-overhangs-dominate-ambiguous-changes.md) changes the sizes, so decide that issue first:

- **O1**: delete this issue.
- **O2**: omit branch names only for ambiguous entries, preserving the field for substitutions and indels that share `MutationTable` in `packages/app-commands/src/commands/homoplasy/` (`summary.rs` or `result.rs`), regenerate schemas (`just gen`), and update the snapshot or unit test of the statistics output (oracle: manual count on a small tree).
- **O3**: filter the ranked ambiguous list to multiplicity ≥ 2 where it is built, with a unit test on a tree with one single and one recurrent ambiguous change (oracle: manual count).

Validation: `just lint-rs`, `just test-rs`, `just generated-check`, and a size measurement of `homoplasy.stats.json` on `data/sc2/5100` and `data/mpox/clade-ii/2000` before and after.
