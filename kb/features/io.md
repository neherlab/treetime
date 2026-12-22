# I/O Formats

## Input Formats

- [x] FASTA (plain text)
- [x] Compressed FASTA (gzip, xz, bzip2, zstd)
- [x] Several FASTA files, numbered in the order of the `--alignment` list, with [partition rules per file](representation.md#partitions); homoplasy and `--translations` accept one file; `ancestral`, `optimize` and `timetree` take a GFF3 `annotation` or `reading_frame` per alignment for partition rules
- [x] GFF3 reader on `noodles-gff`: one model of CDSs, genes and mature peptides; CDSs from `CDS` rows grouped by `ID`, or from gene rows in a sequence without `CDS` rows; phases and strands deduced only where the file fixes them; CDSs across the origin of a circular sequence; a CDS that fails a check left out with a warning; a note per deduction; GenBank and GTF files rejected with a hint ([kb/decisions/annotation-interpretation.md](../decisions/annotation-interpretation.md))
- [/] Stdin input (`-` for at most one input of a run; `--config -` together with an input `-` reads standard input twice: [kb/issues/M-io-stdin-config-and-input-read-twice.md](../issues/M-io-stdin-config-and-input-read-twice.md))
- [x] Newick tree
- [x] Nexus tree
- [ ] PHYLIP alignment ([kb/issues/M-io-phylip-alignment-input-unsupported.md](../issues/M-io-phylip-alignment-input-unsupported.md))
- [x] CSV/TSV dates
- [x] CSV/TSV discrete states (mugration)
- [ ] VCF input (variant call format)
- [ ] Compressed VCF (.vcf.gz)
- [ ] Custom GTR model file

## Output Formats

- [x] FASTA (ancestral sequences)
- [x] Newick (plain, or with BEAST or NHX node comments through `--newick-annotations`)
- [x] Nexus (always with BEAST node comments: mutations, date, trait)
- [x] Branch lengths of Newick and Nexus outputs at full precision, or with `--branch-length-digits` significant digits (1 to 17) ([kb/decisions/tree-files-write-full-precision-branch-lengths.md](../decisions/tree-files-write-full-precision-branch-lengths.md))
- [x] JSON (model document, clock model, graph)
- [x] Per-file sequence outputs of several alignment files (FASTA, Auspice JSON, UShER MAT, Nexus, Newick with `--newick-annotations beast` or `nhx`, ancestral augur node data): `<command>.<n>.<ext>` under `--output-all`, or a `{alignment}` placeholder in the per-file flag; a per-file flag without the placeholder stops with an error
- [x] TSV by default, CSV for `.csv` paths (clock regression, confidence intervals; [packages/app-output/src/output_plan.rs#L730-L737](../../packages/app-output/src/output_plan.rs#L730-L737))
- [x] SVG/PNG/PDF charts (clock regression)
- [x] Graphviz DOT
- [x] Output topology ordering
- [ ] VCF output (v0 writes .vcf for VCF inputs: [kb/issues/M-io-vcf-input-output-unimplemented.md](../issues/M-io-vcf-input-output-unimplemented.md))
- [/] Auspice v2 JSON (schema-validated for all tree-writing commands; no Augur golden master checks the document: [kb/issues/N-io-auspice-output-missing-augur-golden-master.md](../issues/N-io-auspice-output-missing-augur-golden-master.md))
- [x] Skyline TSV (`timetree.coalescent.tsv`, one row per segment; [packages/app-commands/src/commands/timetree/run.rs#L272-L277](../../packages/app-commands/src/commands/timetree/run.rs#L272-L277))
- [ ] Skyline plot ([kb/issues/M-timetree-plot-unimplemented.md](../issues/M-timetree-plot-unimplemented.md); v0: [packages/legacy/treetime/treetime/wrappers.py#L527-L531](../../packages/legacy/treetime/treetime/wrappers.py#L527-L531))
- [ ] Substitution rates TSV
- [ ] Separate outliers TSV (v0: [packages/legacy/treetime/treetime/wrappers.py#L1024-L1025](../../packages/legacy/treetime/treetime/wrappers.py#L1024-L1025)). The v1 clock regression table includes [the `is_outlier` field](../../packages/treetime/src/clock/rtt.rs#L62-L70)
- [ ] Branch mutations TXT
- [ ] Sequence evolution model TXT

### Conditional outputs

The [command tables](../../packages/app-output/src/command_outputs.rs#L43-L140) define the output names. A valid name can still be unavailable for a particular run. For explicit requests the [output conditions](../../packages/app-output/src/output_conditions.rs) explain why:

| Command | Output | When unavailable |
| --- | --- | --- |
| `ancestral`, `timetree`, `optimize`, `homoplasy` | `inferred-tree-nwk` | The run did not build a tree |
| `timetree` | `sequences` | No alignment, input branch lengths, or automatic selection of input branch lengths. In automatic mode the result is known only after [mode selection](../../packages/app-commands/src/commands/timetree/args.rs#L511-L518) |

## v1-Only Formats

- [/] PhyloXML (format type model, reader, and writer in `util-phyloxml`; no command reads or writes PhyloXML: [kb/issues/N-io-phyloxml-crate-unused.md](../issues/N-io-phyloxml-crate-unused.md))
- [x] UShER MAT output (validates global reference nucleotides and writes indels as missing data: [kb/decisions/io-usher-mat-gaps-as-missing-data.md](../decisions/io-usher-mat-gaps-as-missing-data.md); holds the nucleotide mutations only, because MAT states are A, C, G and T [[src](https://github.com/yatisht/usher/blob/ac9c982d937c3bc43e2c16a0b73d30cf2b937118/parsimony.proto#L4-L11)], and UShER tools compute amino-acid changes from them with a GTF annotation)
- [ ] UShER MAT input ([kb/issues/N-io-usher-mat-input-not-wired.md](../issues/N-io-usher-mat-input-not-wired.md))
- [ ] Taxonium JSONL output ([kb/issues/N-io-taxonium-jsonl-output-unsupported.md](../issues/N-io-taxonium-jsonl-output-unsupported.md))
- [ ] MAPLE alignment input ([kb/issues/N-io-maple-alignment-input-unsupported.md](../issues/N-io-maple-alignment-input-unsupported.md))
- [ ] Nextclade NDJSON alignment input ([kb/issues/N-io-nextclade-ndjson-input-unsupported.md](../issues/N-io-nextclade-ndjson-input-unsupported.md))
- [ ] tskit tree sequence input ([kb/issues/N-io-tskit-tree-sequence-input-unsupported.md](../issues/N-io-tskit-tree-sequence-input-unsupported.md))
- [x] YAML serialization
- [x] Compressed FASTA output
- [x] Streaming readers/writers with automatic decompression

## Configuration Input

- [x] `--config` per-command configuration object (JSON or YAML, optionally compressed), in the shape the command serializes to. Precedence: explicit CLI flag, then config file, then default. In `ancestral`, `optimize` and `timetree`, each `alignment` item can set [`partitions`](../../packages/app-commands/src/commands/shared/alignment.rs#L196-L200) to a preset or a list of rules for sites and models. [Multiple commands in one file](../../packages/app-cli/src/cli/pipeline/runner.rs#L55-L73) run as separate `treetime pipeline` steps. Joint inference across data types remains open ([kb/issues/M-config-mixed-partition-analysis-open.md](../issues/M-config-mixed-partition-analysis-open.md))
