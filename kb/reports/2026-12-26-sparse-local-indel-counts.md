# Can sparse likelihood use Fitch references directly?

At `4a3ca2cdd`, a temporary replacement for the bottom-up label selection in `ProfilePath` passed the focused checks. The experiment kept the existing count tree, profile frames and likelihood arithmetic. It tested whether a gapped ancestor needs a canonical reference label. It did not test removal of the entire count index.

## What each pass needs

For a partial group at a node, count its covered Fitch letters and subtract the explicit positions of the **current message**, by letter. Folding can change the explicit positions between fits. The Fitch letters and coverage are stable until the history changes.

- [Backward combination](../../packages/treetime/src/partition/marginal/sparse/backward.rs) skips a position absent at the combining node. A child without data supplies a neutral factor. The insertion normalizer uses the child's own labels and counts.
- [Forward division](../../packages/treetime/src/partition/marginal/sparse/forward.rs) excludes missing child sites and supplies the equilibrium prior at origins. Only inherited positions compare parent and child labels. MAP overrides visit covered ranges only.
- [Edge pairing](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs) skips origins. The default table covers inherited sites. The forward division already split off all origin groups.

Consider a gapped root with one A insertion and one G insertion at the same position. Its covered count is zero. Each child adds one letter from the sequence on its own insertion. Neither the root nor the other child needs to select a common label. A deletion in an otherwise present sequence similarly supplies the removed letters locally.

## Experiment

Both variants started from the literal Fitch root. They removed `profile_labels`, its tie-breaking rule and the postorder traversal. They retained the substitutions. For each indel, they iterated its stored sequence in alignment order, emitting a change from the deleted letter to gap or from gap to the inserted letter. Changes were sorted by position and fed to the existing composition, interval and frame code. Unknowns continued to use the existing coverage mask. There was no lookup of an ancestral sequence to determine the letters of an indel.

1. Applying every recorded edit passed 401 of 409 focused tests. Six failures came from optimizer tests injecting indels on a fully covered edge. Two came from split-alignment hoist cases that also install events directly. The message builder then sought a canonical profile for a gap. This is related to the [fixture consistency issue](../issues/N-sparse-composition-cache-has-no-consistency-check.md).
2. Applying a deletion only where the parent was covered and the child masked, and an insertion only for the opposite transition, passed all 409. Coverage here means outside the endpoint's `non_char` ranges. The second version left the fixtures unchanged. A production implementation should separately check consistency of histories built by topology edits. Silently ignoring inconsistent events could conceal a real defect.

The focused run included marginal partition tests, analytic insertion cases, sparse and dense property comparisons, rerooting, split alignment topology, indel optimization and internal unknown calls. It was not the full workspace suite.

## Reference runs

Release builds ran `optimize` with each dataset's `optimize.yaml`, sparse representation, eight threads and debug logging. Both prototypes matched the rebuilt `4a3ca2cdd` byte for byte on all twelve outputs (model JSON, node data, Newick and NEXUS on each dataset).

| Dataset | Committed seconds | Coverage-aware seconds | Committed peak KiB | Coverage-aware peak KiB |
| --- | ---: | ---: | ---: | ---: |
| Ebola/362 | 0.50 | 0.46 | 66,480 | 69,204 |
| mpox/clade-ii/2000 | 22.87 | 22.17 | 833,704 | 833,444 |
| Lassa/L/500 | 7.89 | 8.59 | 478,744 | 483,420 |

These single runs included input and output, and some compilation overlapped the prototype runs. They establish output agreement. They do not establish a speed or memory improvement.

## Implications for the representation

**Keep a range-count query.** A parent's partial groups can split two overlapping missing runs [4,8) and [6,10) into three intervals. The two whole-run histograms do not determine the histogram of [6,8). A descendant group can also introduce a boundary farther up the tree. A single cached histogram per unknown run cannot answer all these queries.

**Separate edits from coverage.** On a fixed tree, absence of all descendant evidence persists down a path. A resolved gap can have a covered descendant. Only the former supports the monotonicity argument. A newly unknown child has no indel payload for the hidden residues. Its parent still needs those residues for other children. The existing interval index can retain their inherited counts and mask them at the child. Subtract the masked ranges once from the total, and exclude them from the group's query domain.

**Keep long events compact.** The prototype deliberately expanded each indel into per-site changes. This can cost linear space in deleted or inserted bases and inflate candidate capacities even when the likelihood needs no explicit rows. A cleaner implementation would pass only sorted Fitch substitutions to candidate construction, apply the local indel slices directly to the intersected count-tree intervals, and use the Fitch path reader for the rare covered ranges requiring MAP overrides. Use the stored slice for additions and removals. Avoid subtracting a deletion again as an unknown. Validate these operations against per-site Fitch replay, including partial overlaps and changes after rerooting.

## Implementation after the experiment

The [count tree](../../packages/treetime/src/partition/marginal/sparse/counts.rs) now applies compact runs directly. The passes share a [Fitch path reader](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) and use substitutions and explicit rows for candidates. This removes both `ProfilePath` and `ProfileFrame`. On a cache hit, preparation compares the actual root, edge records, canonical slots, inheritance, resolved gaps and coverage. It still [builds the path reader and scans the inputs](../issues/N-sparse-count-cache-validation-cost.md). The cache holds a copy of the root and edge records because the partition can change in place.

The implementation subtracts the deleted letters with an underflow check and adds the inserted letters. It validates the complete event ranges against the differences of the resolved gap sets before updating any counts. This catches missing, partial, reversed and extra events on the responsible edge. The [rerooting case](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_reroot.rs) with one AAA tip and two A-A tips shows why checking only `non_char` would reject a valid deletion. After rerooting, the old root has no evidence for the middle residue but still carries it under its unknown mask. Its outgoing deletions remain necessary.

The optimizer and split-alignment tests that ran likelihood on hand-injected indels now construct gapped alignments. The [split-alignment tests](../../packages/treetime/src/optimize/topology/__tests__/test_split_alignment_topology.rs) verify the inferred events before applying the topology edit.

The [property test](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_prop_path_states.rs) compares covered counts at every node against replayed Fitch sequences for both alignment and sample inputs. A separate regression checks insertion and deletion runs in reverse coordinate order across multiple interval boundaries.

A [cache regression](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs) changes the inserted letter while retaining the same root and coverage. The next update discards the old index and agrees with a fresh fit.

With the release configurations above, the implementation matched all twelve outputs from `4a3ca2cdd` byte for byte. Compilation and testing overlapped these runs, so they provide no reliable measure of runtime improvement.

The workspace run passed 8,356 tests with 25 skipped. The focused run passed all 424 tests, including the malformed history and length mismatch regressions. Workspace Clippy and formatting checks passed.
