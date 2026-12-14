# Partitioned leaf observations for native tree building

**Proposed, 2026-12-17.** Build one topology from sparse leaf observations partitioned during input. Place a sample by the sum of its parsimony costs across partitions. During probabilistic refinement, use each partition's substitution model and relative rate to distinguish placements with similar parsimony scores.

## Scope and defaults

Start with one nucleotide alignment, one tree and the native parsimony builder. The first end-to-end target is `optimize --build-tree` with regrafting enabled. The shared input path also serves `ancestral`, `homoplasy` and `timetree`. Each command keeps its current analysis steps. A build alone ends after parsimony search unless the caller already requests refinement.

A column's assignment must be known before encoding the first leaf. Accept explicit site layouts, including fixed columns from a model document, and the existing annotation or reading-frame rules for genes, coding regions, codon positions and their combinations. A rule can use the alignment length. It cannot depend on observed variability, fitted rates, inferred ancestors or a preliminary tree. Model parameters can be estimated later within fixed partitions.

Use the [existing alignment item syntax](../../packages/app-commands/src/commands/shared/alignment.rs). For example, the proposed build path should accept `-a '{path: aln.fasta, annotation: genes.gff3, partitions: cds}'` and `-a '{path: coding.fasta, reading_frame: 1, partitions: codon-positions}'`. Require the same layouts and diagnostics as the corresponding supplied-tree runs. Keep the current set of analysis commands that accept partition options.

Keep the current whole-alignment path when no partitions are requested. Reuse the existing coverage, overlap, fallback and annotation rules. Every column belongs to exactly one partition. Site exclusion is a separate feature. Keep current restrictions on multiple alignment files for `--build-tree`. Defer changes to library builders, neighbour joining and segment graphs. Reject unsupported combinations explicitly.

## Why one search suffices

For a candidate attachment $x$, partition $p$ contributes the number $C_p(x)$ of additional substitutions on the current mutation-annotated tree. Minimise

$$
C(x) = \sum_p C_p(x).
$$

Every informative site has unit weight. Two partitions with 100 and 1,000 sites contribute their actual costs. Averaging by size, weighting by rates or selecting a best edge independently in each partition would change the objective. A leaf with no observations in a partition contributes zero there. Preserve state sets for ambiguous calls. A gap and an unknown supply no residue evidence during placement.

For example, if placements A and B cost $(0,1)$ and $(1,0)$ in a conserved and a fast partition respectively, both cost one. Use the existing deterministic tie order in the initial tree. With comparable branch lengths and a low substitution rate, an extra change in the conserved partition is less probable, so A can win in refinement. The actual likelihood also depends on branch lengths, profiles and equilibrium frequencies.

### Proposed representation

Use one ordered list of [partition layouts](../../packages/treetime/src/partition/resolve.rs) and one sample index. Give each partition a contiguous interval in a packed coordinate system. Within an interval, local site $i$ comes from `layout.columns[i]`. Store the interval offsets once. For example, a six-site alignment split by codon position has packed column order `[0, 3 | 1, 4 | 2, 5]` in zero-based coordinates. Local site 1 in the second partition is packed position 3 and alignment position 4.

Initialise all partition observations for a leaf by gathering the record in layout order and encoding it against the corresponding reference slices. Store the slices together in one sparse [Query](../../packages/treetime/src/build/query.rs) per sample. A partition view clips and offsets differences, missing runs and gap runs to local coordinates. The leaf owns a sample index into this storage. Names, order, graph nodes and edge identifiers are shared. Materialise local sparse lists only for consumers that need ownership. Never retain both a whole-alignment query and a second set of partition queries for every leaf.

The existing [mutation-annotated tree](../../packages/treetime/src/build/mat.rs) can then keep a single sorted list of substitutions per edge. Iterating that list visits the union of the partition changes exactly once. This computes the sum without a loop over empty partitions at every candidate. An alternative with a separate query and edge list per partition makes the sum explicit but adds per-leaf and per-edge containers and complicates refresh and local rebuilds. Use an explicit sum as the test oracle.

Packed adjacency has no biological meaning. Perform terminal gap handling in alignment coordinates before gathering columns. Keep the distinction between gaps and unknowns. Clip any run crossing a packed boundary before supplying it to a partition. Use [alignment assembly](../algo/partition-assembly.md) to recover contiguous biological events, including runs split across codon positions. Never derive an indel count from the packed stream.

## Implementation sequence

### 1. Resolve the layout once before search

[SequenceInputs](../../packages/app-commands/src/commands/shared/sequence_inputs.rs) currently rejects rules in `check_one_partition_for_build`. It also rejects more than one plan after reading a model document. Factor the graph-independent planning out of `read_partitions`. Pass the run defaults into planning and reuse [resolve_items](../../packages/app-commands/src/commands/shared/partition.rs), the document planner and shared-parameter validation. Preserve plan names, column maps, model assignments and sharing groups through the build. Defer graph-dependent logging and checks until leaves have node keys.

Read the first normalised record to determine length and feed it back into the same stream. Validate annotation, frame, ownership and model compatibility before placing a sample. Emit warnings once. Check subsequent record lengths against the original alignment before indexing. Preserve duplicate-name handling, cancellation and errors for empty input. Keep the public rejection in place until the compressed handoff in step 4 works.

### 2. Encode partition observations during input

Extend the single-file [build input](../../packages/app-commands/src/commands/shared/built_tree.rs) and [Samples::encode](../../packages/treetime/src/build/samples.rs) with the resolved layout. Use an identity view for a whole alignment. For split input allow a bounded scratch row per worker or pack the owned input record before it enters the seed pool. Discard the original sequence after encoding. Retain the existing bounded seed pool and chunk size.

Select the same seed samples for every partition using total missing positions. Initialise each partition reference from those seeds. Preserve reference backfill when all seeds lack a canonical state at a site and a later chunk first observes one. Share one sample order and random seed. Associate the completed observation with its sample before placement, even when placement is batched or reordered. Encoding need not force immediate insertion in file order.

### 3. Verify the combined parsimony search

Keep [one traversal](../../packages/treetime/src/build/placement.rs). The root cost, signed parent-to-child delta and number of shared substitutions are all additive. For an edge, sum the shared counts before testing whether the edge can be split. Use the total edge substitution count in that test. A partition that shares its entire edge and another that shares none can together make a genuine interior placement. Apply the depth bound, preference, tie count and target ordering once to the combined costs.

Audit [batch insertion and rebasing](../../packages/treetime/src/build/pipeline.rs), Fitch refresh, local rebuilds and parsimony SPR for assumptions about physical column order. Preserve packed coordinates when the reference changes. A stale batched target triggers one rescore for the sample. Insert once into the shared tree. Verify that branch-length initialisation uses the same denominator as an equivalent unsplit tree.

### 4. Hand compressed partitions to analysis

Carry the layout together with the encoded samples through `BuiltTree` and `AlignmentRecords`. The current [split_alignment](../../packages/treetime/src/partition/split.rs) preserves `samples` only for a whole alignment. Its general path reads node sequences and drops `samples`. Streamed inputs have no such sequence rows. Removing the CLI guard alone would lose the leaf observations.

Add a compressed input path to the existing split. Map sample names to final graph leaves once, since the built tree is serialised and read back. Give each [compressed Fitch construction](../../packages/treetime/src/build/fitch_partition.rs) its local reference, local sparse observations and shared leaf mapping. Audit masks, variable-column flags, composition and any full-sequence readers for coordinate order. Reuse [partition creation](../../packages/treetime/src/partition/create.rs) and the ordinary supplied-tree analysis pipeline. Dense requests may materialise local rows through their existing path. Keep the sparse path free of full leaf reconstruction.

Enable supported rules and model documents in the analysis commands that already accept them with a supplied tree. Replace the [blanket rejection test](../../packages/app-commands/src/commands/ancestral/__tests__/test_build_tree_samples.rs) with successful partitioned cases and specific unsupported-input tests. Expose the same layout inputs on [standalone build](../../packages/app-commands/src/commands/build/run.rs) through the shared parser. Update help and dry-run diagnostics. Document that partitioning alone preserves the unit-cost objective.

### 5. Refine under partition-specific models

Reuse the [regraft walk](../algo/sparse-regraft-walk.md) and [joint insertion optimiser](../../packages/treetime/src/partition/marginal/sparse/attach.rs). Initialise the partition models and relative rates on the starting tree before the first likelihood round. Honour given rates, parameter sharing and the existing estimation and scale conventions. Keep rates fixed across candidate comparisons in a round. Optimise one set of attachment lengths against the sum of partition log-likelihoods, including the stay. Apply each accepted topology change once and update all partitions.

Keep the initial parsimony tie-break deterministic. During refinement apply parsimony slack to the summed cost, allowing equal-cost candidates within the search radius. Check that no earlier per-partition filter discards a joint contender. Radius, likelihood pruning and the shortlist still limit which candidates are optimised. Local refinement cannot guarantee revisiting every initial tie. Record how often the better placement is screened out before considering changes to the search policy.

Use substitution evidence alone for topology scoring. In a subtree with no data at a site the inherited letter contributes no evidence or mutation. Repair Fitch indels and deleted letters after accepting a move. Preserve the existing optional indel treatment for branch-length fitting and polytomy resolution.

## Acceptance tests

| Check | Fixture and expected result |
|---|---|
| Streaming | Compare explicit blocks, interleaved columns, annotated genes and codon positions with the ordinary split on the same records. Include overlapping genes, reverse-strand CDS, frame offsets, fallback columns, out-of-order names and a site first observed after the seed pool. Verify identifiers, local calls and round-trip alignment coordinates. |
| Placement | On small trees enumerate every node and edge without pruning. Compute costs independently from per-partition observations on the same fixed tree. Check summed costs, admissible targets, winner and tie count against the packed walk. Include a split supported by one shared change in one partition and one unshared change in another. |
| Invariance | Compare a whole alignment with several complete disjoint layouts at fixed sample order and seed. Require the same parsimony score, target choices and topology through refresh, rebuild and SPR. Repeat across thread counts. The no-rule path must retain its current output. |
| Missing data | Include an entirely missing partition on a tip and on a clade, long deletions, ambiguous calls, and gaps that meet only in packed order. Compare gaps with unknowns during placement and likelihood scoring. Check assembled indels in original coordinates after a move. |
| Handoff | Save the starting tree and run the ordinary partitioned analysis on that tree and the original alignment. Compare per-partition observations, edge objectives, resolved mutations and likelihoods with the streamed route under identical settings. Check the sparse fold tolerance and use dense evaluation on small fixtures. |
| Likelihood tie | Construct two symmetric placements with conflicting informative patterns and identical background sites. Hold lengths and substitution parameters fixed. Equal rates should tie within numerical tolerance. With unequal known rates, verify the direction by full-tree likelihood and swap rates to reverse it. Then compare jointly optimised scores against full recomputation at the returned lengths. Test fitted rates separately with enough informative sites to estimate them. |
| Search and errors | Compare unfiltered and screened targets on the tie fixture. Verify that both contenders reach likelihood scoring with zero slack when jointly best. Test invalid layouts, conflicting model inputs, length mismatch, cancellation and unsupported builders. No invalid plan should produce a tree. |

## Release measurements and delivery

Follow the [canonical benchmark protocol](../reports/2026-12-17-implicit-node-seqs-clean-benchmark.md) with the same seeds, thread counts and search settings. Compare the current whole-alignment baseline, the new identity path, explicit blocks and annotation-derived partitions where annotations are available. Add a synthetic many-gene alignment with shared missing runs. Measure input and encoding, parsimony construction, Fitch handoff, model fitting and each refinement round separately. Record peak RSS, stored query bytes, missing-run counts, placement ties, proposed and accepted moves and final parsimony cost.

Compare topology quality by rescoring all candidate trees under the same fixed evaluation model and partition layout. Report fitted rates and within-model likelihood gains separately. A higher likelihood after adding model parameters alone cannot establish better placement. Check that the identity path has no material regression and investigate memory growth proportional to alignment length times tip count.

Land layout planning and equivalence tests first. Follow with streaming and search, then the compressed handoff and public options, then refinement tests and the benchmark report. Track delivery in [native partition support](../issues/M-build-native-partitioned-placement.md) and [early input validation](../issues/N-build-other-inputs-checked-after-the-tree-build.md). The [site exclusion question](../issues/N-build-uses-all-sites-of-the-alignment-files.md) remains independent.
