# Command outcome lists output files left by earlier runs

`CommandOutcome.output_files` tells the app which files a run wrote. `fn written_files()` [packages/app-backend/src/command.rs#L409-L423](../../packages/app-backend/src/command.rs#L409-L423) builds the list after the run from the output plan and the file system, not from the files the run wrote:

- A planned path is listed when a file exists there. An output that the run skips because it has no data (for example the coalescent table that `--output-selection coalescent` plans for a `timetree` run without `--coalescent`) is listed when an earlier run into the same folder wrote it
- A per-CDS amino-acid FASTA template is listed by a folder scan in `fn existing_files()` [packages/app-backend/src/command.rs#L442-L476](../../packages/app-backend/src/command.rs#L442-L476): every file whose name starts with the text before the first placeholder and ends with the text after it. Files of CDSes that the run did not reconstruct match too
- The scan treats a CDS placeholder in the name of any planned output as a template, although the commands expand it only in the name of the amino-acid FASTA (`--output-translations`) and write every other output under its literal name, such as a tree output `res.%GENE.nwk`
- The scan splits the file name at the first CDS placeholder token it finds (`{cds}`, then `%GENE`), so a template with both tokens (`aa.{cds}.%GENE.fasta`) keeps the second token in the suffix and matches no written file

The app gives each run its own new `out/` folder (`fn RunStore.create()` in `packages/app-backend/src/runs/store.rs`) and sets the output paths itself, so no run of the apps shows a wrong list. The defect appears when a caller runs a command into a folder that already holds outputs.

The run knows the exact paths: the output plan and, for the amino-acid FASTA, the expanded per-CDS paths that the ancestral runner checks for collisions (`fn cds_output_paths()` [packages/app-commands/src/commands/ancestral/aa_node_data.rs#L150](../../packages/app-commands/src/commands/ancestral/aa_node_data.rs#L150)).

## Fix direction

Return the written paths from the runners, or record them in a sink that every writer reports to, and build `output_files` from that record. Delete the folder scan.

## Validation

- A `timetree` run without `--coalescent` and with `--output-selection coalescent` into a folder that holds a coalescent table from an earlier run does not list the table
- A run with a tree output `res.%GENE.nwk` lists that file and no other file whose name starts with `res.`
- An ancestral run with `--cds-selection=S` into a folder that holds the FASTA of CDS `M` lists only the FASTA of `S`
