# Sparse tree inference: integration report

Mon 21 Dec 2026

This report describes the integrated revision as of that date. The optimizer
has since [retired likelihood SPR](../proposals/likelihood-spr-refinement.md).
The CLI and configuration schema no longer accept the regraft settings.
The tracelog retains `objective` and drops `phase`.

[Stack #985](https://github.com/neherlab/treetime/stack/985) supersedes [PR #973](https://github.com/neherlab/treetime/pull/973). The 11 pull requests retain the original approach: reconstruct node sequences from root states and branch changes, and share likelihood profiles across sites. Integration tightened the sharing rule, corrected site counts after tree edits and changed how the optimizer ranks competing subtree moves.

**Still open.** A four-tip case that failed after a move and a collapse now returns a tree. The original 20,000-sample failure produced the same error, but its input was unavailable for a repeat run. The earlier large-scale tree quality rankings also need new scores because the old scoring step could change the topology. See [Issue history](#issue-history).

## What changed in the results

- **Profile sharing:** Adding a floor hid differences between very small probabilities. In a four-tip example, the log odds sent to one tip changed from -25.84 to -29.72. Removing the floor restored agreement with the dense calculation. A separate absolute limit protects near ties between common states. [[record](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/decisions/sparse-fold-relative-tolerance.md?plain=1#L13-L19)]
- **Tree edits:** In a separate four-tip example, a collapsed path stored a deletion of A followed by an insertion of T. The site count still used A. Recording the net substitution A to T preserved the observed letter and the site count.
- **Move selection:** Previously, a move could outrank another because refitting the current placement improved its score. Ranking now uses the same baseline as acceptance. [[before](https://github.com/neherlab/treetime/blob/21ba4d1792b2dc9dfa8dd5e0e80d78486d6fcf66/packages/treetime/src/partition/marginal/sparse/regraft_round.rs#L57-L93)] [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/regraft_round.rs#L60-L89)]
- **Experimental scorer:** The later wide-node work shares products across placements. The local approximation ranked a different placement first in 3 of 60 synthetic searches. It remains available only in tests. The CLI still uses grouped likelihoods. [[src](https://github.com/neherlab/treetime/blob/5f7f4b58ffee16f38220aa36a917e5b114d32b46/packages/treetime/src/partition/marginal/sparse/walk/local/product.rs#L115-L124)] [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/walk.rs#L1-L5)]

### Cost of sharing profiles

The comparison below varied only the sharing rule on a synthetic tree with 1,024 tips and 4,096 sites. Times are medians for a single thread. The two limits preserved all 4,190,208 internal calls relative to the strict comparison on this input. They bound one profile replacement, not the total error in a tree or its dates. [[record](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/decisions/sparse-fold-relative-tolerance.md?plain=1#L36-L53)]

| Sharing rule | Time (s) | Peak memory (MiB) | Internal calls differing from the strict comparison |
| --- | ---: | ---: | ---: |
| `1e-3` log ratio with `1e-12` floor | 0.360 | 61 | 32 |
| `1e-3` log ratio with `1e-12` absolute limit, no floor | 0.380 | 64 | 0 |
| Strict log ratio of `1e-12` without a floor | 0.930 | 156 | 0 |

### Revisions and evidence

The comparison covers `implicit-node-seqs-clean` at `21ba4d1` and its extension `simplify-missing-data-handling` at `5f7f4b5`. The stack targets `rust` at `75c9fbe`. The source and test links below point to the integrated code at `1c147e2` unless marked **before** or **earlier**. Links to deleted issues open the files before removal. The checks cover the cases they describe; agreement on those cases does not establish general equivalence.

## Model fitting and sparse computation

### Model files and rate fitting

- The model reader now rejects unknown fields instead of silently dropping settings. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/gtr/get_gtr.rs#L41-L45)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/gtr/__tests__/test_model_document.rs#L69-L88)]
- Parameter sharing now requires at least one parameter. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/share.rs#L263-L268)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/__tests__/test_share.rs#L64-L85)]
- A partition with a fixed model cannot join a group that fits shared frequencies or exchange rates. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/share.rs#L295-L305)]
- A fit with no observed branch time and no positive pseudo-count now returns an input error instead of non-finite rates. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/gtr/infer_gtr/common.rs#L63-L69)]
- The transition-count tests distinguish a clade without observations from one with balanced observations. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/shared/data.rs#L37-L50)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/discrete/__tests__/test_transition_counts.rs#L9-L39)]
- Cancellation during a likelihood evaluation now stops the rate search and preserves the cancellation error. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/gtr/refinement.rs#L198-L219)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/gtr/__tests__/test_refinement.rs#L270-L293)]
  - [kb/issues/N-gtr-cancel-in-bracket-search-loses-its-error-type.md](https://github.com/neherlab/treetime/blob/7b050d1399c506d98a71bde7cad05ab01ac460dd/kb/issues/N-gtr-cancel-in-bracket-search-loses-its-error-type.md?plain=1)
- The model round-trip test now uses a fixed seed. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/gtr/__tests__/test_prop_model_document_roundtrip.rs#L12-L33)]
  - [kb/issues/N-test-model-document-roundtrip-property-unseeded.md](https://github.com/neherlab/treetime/blob/7b050d1399c506d98a71bde7cad05ab01ac460dd/kb/issues/N-test-model-document-roundtrip-property-unseeded.md?plain=1)
- External builders retain their own rate settings. For example, IQ-TREE still receives the requested rate variation. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/build/library_params/iqtree.rs#L193-L206)]
  - [kb/decisions/remove-discrete-gamma-rate-variation.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/decisions/remove-discrete-gamma-rate-variation.md?plain=1)
- Issues retired with discrete gamma categories:
  - [kb/issues/M-gtr-gamma-quantile-does-not-converge-for-some-accepted-shapes.md](https://github.com/neherlab/treetime/blob/75c9fbe22e11f4dcfaff64e552bf942c84cff1fb/kb/issues/M-gtr-gamma-quantile-does-not-converge-for-some-accepted-shapes.md?plain=1)
  - [kb/issues/M-gtr-gamma-shape-search-stops-on-a-flat-likelihood.md](https://github.com/neherlab/treetime/blob/7b050d1399c506d98a71bde7cad05ab01ac460dd/kb/issues/M-gtr-gamma-shape-search-stops-on-a-flat-likelihood.md?plain=1)
  - [kb/issues/M-timetree-partition-rates-drift-through-the-rounds-with-gamma-categories.md](https://github.com/neherlab/treetime/blob/75c9fbe22e11f4dcfaff64e552bf942c84cff1fb/kb/issues/M-timetree-partition-rates-drift-through-the-rounds-with-gamma-categories.md?plain=1)
  - [kb/issues/N-optimize-gamma-shape-step-repeats-backward-passes.md](https://github.com/neherlab/treetime/blob/75c9fbe22e11f4dcfaff64e552bf942c84cff1fb/kb/issues/N-optimize-gamma-shape-step-repeats-backward-passes.md?plain=1)
  - [kb/issues/N-optimize-sparse-gamma-edge-contributions-scale-with-site-patterns.md](https://github.com/neherlab/treetime/blob/75c9fbe22e11f4dcfaff64e552bf942c84cff1fb/kb/issues/N-optimize-sparse-gamma-edge-contributions-scale-with-site-patterns.md?plain=1)
  - [kb/issues/N-timetree-gamma-rate-categories-effect-on-dates-unmeasured.md](https://github.com/neherlab/treetime/blob/75c9fbe22e11f4dcfaff64e552bf942c84cff1fb/kb/issues/N-timetree-gamma-rate-categories-effect-on-dates-unmeasured.md?plain=1)

### Sparse profiles

- For a site to share a profile, each pair of positive probabilities must differ by at most `1e-3` in absolute log ratio and `1e-12` in absolute probability. The comparison no longer adds a floor. [[before](https://github.com/neherlab/treetime/blob/5f7f4b58ffee16f38220aa36a917e5b114d32b46/packages/treetime/src/partition/marginal/sparse/message.rs#L373-L376)] [[limits](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/message.rs#L24-L25)] [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/message.rs#L461-L465)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs#L205-L230)]
  - [kb/decisions/sparse-fold-relative-tolerance.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/decisions/sparse-fold-relative-tolerance.md?plain=1)
- A zero probability matches only zero. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/message.rs#L461-L465)]
- Each site now uses the profile of the group that covers it, falling back to the default only outside those groups. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/storage/sparse.rs#L234-L246)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs#L117-L154)]
- Deterministic reconstruction reports the most likely state of a shared profile even when it differs from the storage label. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/reconstruct.rs#L36-L68)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/__tests__/test_mutations.rs#L12-L29)]
- The forward pass now divides out the child's own contribution on each interval. Equal parent profiles can have different child factors. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/forward.rs#L307-L332)]
- Earlier reports:
  - [kb/issues/M-sparse-forward-messages-disagree-with-root-likelihood-on-gapped-data.md](https://github.com/neherlab/treetime/blob/78575938e0ef265a645ba8f5503fb576b9c844a1/kb/issues/M-sparse-forward-messages-disagree-with-root-likelihood-on-gapped-data.md?plain=1)
  - [kb/issues/M-sparse-marginal-zero-multiplicity-nan.md](https://github.com/neherlab/treetime/blob/c952c66938683f395e0958af191b9dd1cc5ff97d/kb/issues/M-sparse-marginal-zero-multiplicity-nan.md?plain=1)
  - [kb/issues/M-sparse-non-root-posterior-folds-sites-where-a-child-disagrees.md](https://github.com/neherlab/treetime/blob/da9fe2ec8ca7c333dad54bbb85653044388f67b9/kb/issues/M-sparse-non-root-posterior-folds-sites-where-a-child-disagrees.md?plain=1)

### Work per interval and per alignment

- Gap and missing-data lookups now use binary search at interval boundaries. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/seq/indel.rs#L145-L148)] [[lookup](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime-utils/src/interval/range.rs#L9-L16)]
  - [kb/issues/N-utils-range-contains-scans-every-range.md](https://github.com/neherlab/treetime/blob/ca3b81ccee4b5f1cd6e348fbee27ba097a4fb8d4/kb/issues/N-utils-range-contains-scans-every-range.md?plain=1)
- Wide nodes can now reuse repeated patterns of missing children. Previously, the pass stopped grouping at 16 children. [[before](https://github.com/neherlab/treetime/blob/5f7f4b58ffee16f38220aa36a917e5b114d32b46/packages/treetime/src/partition/marginal/sparse/message.rs#L304-L308)] [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/message.rs#L391-L402)]
- The number of interval boundary events sets the storage budget for child factors. Once the budget runs out, the pass streams the remaining intervals. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/message.rs#L364-L411)]
  - [kb/issues/M-ancestral-sparse-marginal-stores-a-profile-per-clade-level-no-data-site.md](https://github.com/neherlab/treetime/blob/c31df90af26e0bf3857fd57b7992d73b166ac25d/kb/issues/M-ancestral-sparse-marginal-stores-a-profile-per-clade-level-no-data-site.md?plain=1)
- The partition summary now identifies variable columns once per encoded alignment. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/app-commands/src/commands/shared/partition.rs#L81-L87)]

## Tree operations and reconstruction

### Tree edits

- Rerooting now recomputes which sites have observations below each regrouped node. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/reroot.rs#L85-L138)]
  - [kb/issues/M-reroot-sparse-root-sequence-drops-unknown-ranges.md](https://github.com/neherlab/treetime/blob/c56181d46406de5189ad091ec2bd482bea1839a5/kb/issues/M-reroot-sparse-root-sequence-drops-unknown-ranges.md?plain=1)
- When two edges collapse, the new edge records the change between the endpoints. A deletion followed by insertion of a different letter becomes one substitution. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/alignment_indels.rs#L162-L216)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/optimize/topology/__tests__/test_split_alignment_topology.rs#L85-L121)]
  - [kb/issues/M-sparse-edge-merge-composes-substitutions-and-indels-separately.md](https://github.com/neherlab/treetime/blob/56be1e719f46764580f046ef073eced26be42795/kb/issues/M-sparse-edge-merge-composes-substitutions-and-indels-separately.md?plain=1)
- In the four-tip regression case, a regraft followed by a collapse now counts the replaced site once. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/edge_profiles.rs#L100-L130)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs#L30-L71)]
- After a move, inherited gaps no longer count as evidence that a descendant had an observed gap. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/optimize/topology/regraft.rs#L356-L366)]
- A move preserves the boundaries of separate insertions on unaffected parts of the tree. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/optimize/topology/regraft.rs#L144-L151)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/optimize/topology/__tests__/test_split_alignment_topology.rs#L335-L355)]
  - [kb/issues/M-optimize-indel-event-count-after-composition.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/issues/M-optimize-indel-event-count-after-composition.md?plain=1): whether to count original events or net changes on a collapsed path remains open.

### Reconstruction and output

- An imputed sparse tip now inherits a parent gap at an unknown site. [[earlier](https://github.com/neherlab/treetime/blob/c56181d46406de5189ad091ec2bd482bea1839a5/packages/treetime/src/partition/marginal/sparse/reconstruct.rs#L233-L238)] [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/history.rs#L147-L165)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/ancestral/__tests__/test_internal_unknown_states.rs#L151-L195)]
- If the parent state was sampled, a clade without observations inherits that draw. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/ancestral/partition.rs#L140-L165)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/__tests__/test_resolved_history.rs#L247-L264)]
- When a single tip is also the root, its ambiguity codes reflect the root posterior. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/reconstruct.rs#L165-L184)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/__tests__/test_resolved_history.rs#L353-L378)]
- Deletion annotations now use the letters reported for the parent. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/history/output.rs#L290-L306)]
- Insertion annotations at observed tips retain the observed letters. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/history/output.rs#L309-L330)]
- The choice of ambiguity codes for node data no longer depends on which sequences the FASTA output includes. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/app-commands/src/commands/ancestral/run.rs#L329-L341)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/app-commands/src/commands/ancestral/__tests__/test_ambiguity_report.rs#L42-L52)]
- The compact node-data output avoids collecting full sequences. Consumers that need them can request `--node-data-sequences`. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/app-commands/src/commands/ancestral/run.rs#L297-L317)]
  - [kb/decisions/ancestral-node-data-without-node-sequences.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/decisions/ancestral-node-data-without-node-sequences.md?plain=1)
- The dating loop now compares reconstructed states at nodes present in both rounds. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/timetree/convergence/sequence_changes.rs#L9-L39)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/timetree/convergence/__tests__/test_sequence_changes.rs#L36-L53)]

### Tree building

- The native builder now computes the reference from all input records. An atypical first batch no longer determines the reference. [[before](https://github.com/neherlab/treetime/blob/21ba4d1792b2dc9dfa8dd5e0e80d78486d6fcf66/packages/treetime/src/build/samples.rs#L35-L44)] [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/build/samples.rs#L30-L60)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/build/__tests__/test_samples.rs#L12-L40)]
- The placement order now follows the selected policy: input order, fewest missing sites first or a seeded shuffle. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/build/pipeline.rs#L344-L357)]
- The FASTA reader stops after the first error. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime-io/src/fasta.rs#L176-L183)]
- A read failure and a malformed record now produce distinct errors. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/build/build_tree.rs#L164-L172)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/build/__tests__/test_build.rs#L34-L59)]
- Native builders still encode samples as they read the records. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/build/build_tree.rs#L215-L227)]
- External builders still receive full alignments. These builds and multi-file joins can buffer the input. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/build/build_tree.rs#L228-L256)]
  - [kb/issues/N-build-holds-the-whole-alignment-in-memory.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/issues/N-build-holds-the-whole-alignment-in-memory.md?plain=1)
- After pruning, reconstruction matches each remaining leaf to its sample by name. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/build/samples.rs#L140-L159)] [[pruning](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/prune/pipeline.rs#L48-L70)]
- The multi-file join matches records by name, so files can list the same samples in different orders. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/app-commands/src/commands/shared/build_alignment.rs#L121-L139)]
- Partition decoding selects the columns assigned to that partition. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/build/samples.rs#L161-L183)] [[caller](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/split.rs#L310-L319)]
- Whole-alignment Fitch reconstruction reuses the native builder's encoded samples. This path stays internal to the library. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/split.rs#L321-L339)] [[decoder](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/build/fitch_partition.rs#L28-L40)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/app-commands/src/commands/ancestral/__tests__/test_build_tree_samples.rs#L42-L64)]

### Regrafting

- The parsimony filter now evaluates placements on the tree that remains after pruning the subtree. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/walk/parsimony.rs#L24-L70)] [[caller](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/walk.rs#L97-L112)]
- The walk now handles unknown states without looking them up as canonical letters. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/path_states.rs#L140-L148)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/__tests__/test_attach.rs#L60-L92)]
  - [kb/issues/H-optimize-regraft-path-states-reject-n-at-scale.md](https://github.com/neherlab/treetime/blob/bd5b84004373453d51eec39dbab78e70c0226a3d/kb/issues/H-optimize-regraft-path-states-reject-n-at-scale.md?plain=1)
- A regression test compares grouped edge counts with a site-by-site expansion. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/edge_profiles.rs#L61-L132)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs#L263-L276)]
  - [kb/issues/N-sparse-fixed-pairs-pair-groups-by-first-range.md](https://github.com/neherlab/treetime/blob/6ce6d8073a1f50db27ac2e35798a3aac0ed91e2f/kb/issues/N-sparse-fixed-pairs-pair-groups-by-first-range.md?plain=1)
- Sibling products stay in log space until the walk combines them with the other messages. This avoids premature underflow at wide nodes. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/walk.rs#L645-L654)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/__tests__/test_attach.rs#L453-L513)]
- The walk reports the subtree and placement when a score is not finite. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/walk.rs#L565-L576)]
- The walk checks for cancellation before scoring each placement. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/walk.rs#L519-L520)]
- Ranking and acceptance now use the better of the original and refitted current placements as the baseline. Refitting alone could previously make one move outrank a better topology change. [[before](https://github.com/neherlab/treetime/blob/5f7f4b58ffee16f38220aa36a917e5b114d32b46/packages/treetime/src/partition/marginal/sparse/regraft_round.rs#L48-L75)] [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/regraft_round.rs#L60-L89)]
- The final phase starts from the best fit of the regraft phase. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/optimize/run_loop.rs#L123-L128)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/optimize/__tests__/test_loop_history.rs#L29-L47)]
- The optimizer restores the best fit of the final phase before returning the tree. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/optimize/run_loop.rs#L395-L406)] [[caller](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/optimize/run_loop.rs#L84-L85)]
- Recounting insertion and deletion events preserves their fitted rates. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/optimize/indel.rs#L68-L81)] [[caller](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/optimize/run_loop.rs#L139-L149)]

## Command-line behavior and verification

### Optimizer settings and trace output

- The CLI checked that `--regraft-slack` has a matching `--regraft-radius` after combining the configuration file and command line. Either source could supply the radius. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/app-commands/src/commands/optimize/args.rs#L147-L153)]
- The CLI rejected regrafting with dense reconstruction. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/app-commands/src/commands/optimize/args.rs#L280-L297)]
- A radius of zero skipped the placement search but retained both fits. Omitting the radius ran the ordinary optimizer. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/regraft_round.rs#L20-L25)] [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/app-commands/src/commands/optimize/__tests__/test_tracelog.rs#L13-L51)]
- Each row of `--output-tracelog` identified its `phase` and `objective`. This distinguished fits that shared an iteration number or had a zero indel term. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/optimize/trace.rs#L4-L26)]
- The help text stated when a search stopped and how many placements received a local fit. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/app-commands/src/commands/optimize/args.rs#L473-L505)]
- The generated configuration schema included the regraft settings. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/schemas/input-config-optimize.schema.json#L183-L198)]

### Regression checks and benchmark scoring

- The likelihood test compares the dense and sparse results with the sum of IQ-TREE site scores for a fixed model. [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/gtr/__tests__/test_gm_gtr_iqtree.rs#L8-L21)]
- The wide-node test uses the same settings type as the optimizer and compares the placement score with a fresh reconstruction. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/__tests__/test_attach.rs#L490-L513)]
- The experimental local scorer ranked the grouped winner first in 57 of 60 searches on a synthetic 32-tip tree and in the top three in all 60. The earlier benchmark on a larger tree reported 83 top-three misses in 8,122 searches under a different sharing rule. [[test](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/packages/treetime/src/partition/marginal/sparse/__tests__/test_attach/tests/local.rs#L123-L211)]
  - [kb/issues/M-sparse-local-screen-misses-regraft-candidates.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/issues/M-sparse-local-screen-misses-regraft-candidates.md?plain=1)
- The benchmark scripts refuse to overwrite an existing run directory. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/dev/bench/run_one.sh#L51-L55)]
- The table generator checks the attempt ID and the alignment and tree hashes before accepting a score. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/dev/bench/table.py#L89-L109)]
- The scorer now requires a one-to-one match between tree tips and alignment records. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/dev/bench/fitch.py#L61-L69)]
- Parsimony scoring includes ambiguous columns when the observations have no state in common. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/dev/bench/fitch.py#L72-L87)]
- Likelihood scoring disables topology edits so that the score describes the tree the builder produced. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/dev/bench/score_one.sh#L73-L76)]
- The scorer checks that the output tree has the same clades as the input tree. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/dev/bench/fitch.py#L53-L60)]
- The benchmark now reads the best sequence likelihood from the trace at full precision. [[src](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/dev/bench/score_one.sh#L23-L42)]
- The revised scoring protocol and the limits of the earlier results are documented in:
  - [dev/bench/README.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/dev/bench/README.md?plain=1)
  - [kb/reports/2026-12-19-large-scale-tree-building-benchmark.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/reports/2026-12-19-large-scale-tree-building-benchmark.md?plain=1)

## Issue history

### Filed during integration

- [kb/issues/M-dev-bench-large-scale-quality-tables-come-from-unchecked-scores.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/issues/M-dev-bench-large-scale-quality-tables-come-from-unchecked-scores.md?plain=1): the earlier trees have not been rescored.
- [kb/issues/N-optimize-results-depend-on-input-branch-lengths-that-the-initial-guess-replaces.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/issues/N-optimize-results-depend-on-input-branch-lengths-that-the-initial-guess-replaces.md?plain=1): input lengths can influence the initial model even if the optimizer later replaces them.
- [kb/issues/M-sparse-local-screen-misses-regraft-candidates.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/issues/M-sparse-local-screen-misses-regraft-candidates.md?plain=1): the local shortlist can miss a better placement.

### Tracked in the original PR

- [kb/issues/H-optimize-regraft-sparse-edge-profile-pairing-underflows-at-scale.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/issues/H-optimize-regraft-sparse-edge-profile-pairing-underflows-at-scale.md?plain=1): the four-tip case is fixed. The 20,000-sample run remains unverified.
- Placement:
  - [kb/issues/M-build-native-partitioned-placement.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/issues/M-build-native-partitioned-placement.md?plain=1)
  - [kb/issues/N-build-regraft-walk-refuses-subtrees-below-a-binary-root.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/issues/N-build-regraft-walk-refuses-subtrees-below-a-binary-root.md?plain=1)
- Performance:
  - [kb/issues/N-build-regraft-rounds-rerun-the-marginal-passes.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/issues/N-build-regraft-rounds-rerun-the-marginal-passes.md?plain=1)
  - [kb/issues/N-build-regraft-walk-gathers-insertion-sites-anew.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/issues/N-build-regraft-walk-gathers-insertion-sites-anew.md?plain=1)
  - [kb/issues/N-optimize-regraft-walk-dominates-a-round.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/issues/N-optimize-regraft-walk-dominates-a-round.md?plain=1)
  - [kb/issues/N-sparse-root-polytomy-keeps-more-contribution-entries.md](https://github.com/neherlab/treetime/blob/1c147e2f30fceeacd26090ab2cc8ec513803c6b5/kb/issues/N-sparse-root-polytomy-keeps-more-contribution-entries.md?plain=1)
- Addressed in the stack:
  - [kb/issues/H-optimize-regraft-path-states-reject-n-at-scale.md](https://github.com/neherlab/treetime/blob/21ba4d1792b2dc9dfa8dd5e0e80d78486d6fcf66/kb/issues/H-optimize-regraft-path-states-reject-n-at-scale.md?plain=1)
  - [kb/issues/N-sparse-fixed-pairs-pair-groups-by-first-range.md](https://github.com/neherlab/treetime/blob/21ba4d1792b2dc9dfa8dd5e0e80d78486d6fcf66/kb/issues/N-sparse-fixed-pairs-pair-groups-by-first-range.md?plain=1)
  - [kb/issues/N-test-model-document-roundtrip-property-unseeded.md](https://github.com/neherlab/treetime/blob/21ba4d1792b2dc9dfa8dd5e0e80d78486d6fcf66/kb/issues/N-test-model-document-roundtrip-property-unseeded.md?plain=1)
