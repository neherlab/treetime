# Partial pipeline runs miss a skipped producer of CDS files derived from an annotation

With `--steps`, the producer check of `fn reject_missing_upstream` in [packages/app-cli/src/cli/pipeline/safety.rs](../../packages/app-cli/src/cli/pipeline/safety.rs) expands the translation outputs of a skipped step only over its explicit `cds_selection` (`fn step_cds_names`), so that an unrelated skipped step does not need its annotation file. A skipped step `a` that derives CDS `F` from its annotation and writes `aa/{cds}.fasta` therefore lists no file. A selected step `b` that lists `F` and reads `aa/{cds}.fasta` passes validation when `aa/F.fasta` is absent, and the dry run passes; the real run fails when `b` opens the missing file. Listing `F` in the `cds_selection` of both steps gives the intended diagnostic.

## Fix direction

Expand a skipped step over the CDS names that the selected consumers read from its template, without reading the annotation of the skipped step: a skipped translation template that matches a selected template input produces the files of the consumer's CDS names.
