# Sparse reconstruction and observation overlays

Proposed for `implicit-node-seqs-clean` at `fe82c9853`. The starting implementation is described in [Ancestral reconstruction](../algo/ancestral.md). Paths below are relative to `packages/treetime/src` unless specified.

## Contract

Parsimony provides a root sequence, edge events and node observations. Marginal inference computes likelihoods and posterior profiles in those coordinates. A resolved history provides a root and sparse edge edits for output. The two histories can share unchanged data. Updating an inferred state must never change the reference used to evaluate a likelihood.

For a column with data somewhere in the tree, follow the rules below in order.

| Case | Resolved history | Output with observations restored |
| --- | --- | --- |
| An inferred insertion or deletion changes gap status | Apply the indel, preserving its span and payload | Preserve observed gaps |
| No residue evidence anywhere below the child | Inherit the resolved parent letter wherever present, even on a long edge | Restore unknown calls at leaves |
| Ambiguous leaf with a proper subset of allowed letters | Select a compatible Fitch state or the highest posterior compatible state, using the existing tie policy | Restore the original ambiguity symbol |
| Determined leaf | Use its observed letter | Same |
| Internal site with evidence | Use the inferred state, encoding a correction only when needed | Same |

No inferred substitution enters or occurs inside an unobserved subtree. A reported change into an unknown or ambiguous symbol describes an observation. It contributes no extra evolutionary event. Keep the existing rules for counting changes between disjoint state sets. Preserve structural indels separately. A parsimony gap at an internal node does not imply that all descendants lack data.

At a globally unobserved column there is no parent letter to inherit at the root. Preserve the existing root convention for each method, including prior-based marginal reconstruction where applicable. Descendants inherit that choice subject to gap status. Such columns contribute no data to model fitting. Cover the single-node case explicitly.

The inheritance rule defines a reported point estimate. The posterior distribution at an unobserved node can still differ from its parent's. Keep exact likelihoods, explicit posterior queries, transition counts and topology scores. Preserve the existing sampling distribution in the first implementation. Do not silently apply deterministic inheritance to posterior samples.

## Proposed sequence of changes

### 1. Establish reference tests and measure the current behavior

- Add a small fixture with a resolved parent differing from its Fitch reference, an entirely unknown internal clade, a sibling with data, a gapped child, and an ambiguous tip. Include a long edge on which the prior would change the marginal mode. Use a second fixture with all tips unknown at one column.
- Build an independent test oracle by materializing tiny sequences in preorder. At unobserved positions copy the resolved parent. Elsewhere compare with dense marginal calls or a compatible Fitch choice. Restore original tip symbols only on the emitted copy. Compare the sparse edit stream with direct parent-child differences from that oracle.
- Record current behavior for the four combinations of imputation and ambiguous reporting. Test mutation-only, sequence-only and combined output with leaves included and excluded. Mark intentional changes to inferred substitutions separately from output-format compatibility.
- Save baseline log likelihoods, transition statistics, branch objectives and insertion scores. Count explicit profiles, MAP corrections, retained output events and calls to full-sequence materialization in test builds. Separate output size from inference work.

### 2. Give each kind of missingness one owner

Files include `partition/fitch/{passes,partition}.rs`, `partition/storage/sparse.rs`, and `partition/marginal/sparse/{backward,path_states}.rs`.

- Keep leaf unknown runs, gaps and ambiguous calls on the observation side. Check whether the Fitch state sets round-trip the original normalized input symbols. Retain a sparse original symbol only where conversion would lose information.
- Define subtree coverage per partition. At a tip, no residue data means the union of unknowns and gaps. At an internal node, intersect the no-data ranges of the participating children. A compatible ambiguity supplies evidence. Use partition inheritance to determine contributing children.
- Compare the result with existing `unknown`, `non_char` and `child_no_data` on a mixed gap/unknown fixture and after rerooting and regrafting. Reuse an existing field only for identical semantics. Otherwise keep a distinct derived coverage mask, shared or borrowed by the incoming edge. Recompute affected ancestors after topology edits.
- Keep the grouping sweep for partially observed sites. A group with several disjoint ranges may cross changes in a child's coverage or profile. Retain the regression seed for this case.

Acceptance requires identical coverage to a dense tip-by-tip oracle, with no range expansion in production coverage construction.

### 3. Derive one resolved edit stream per edge

Files include `partition/marginal/sparse/{forward,mutations,reconstruct,sequences}.rs`, `partition/marginal/reconstruction.rs` and `partition/fitch/partition.rs`.

- Reconcile `compute_ml_subs_for_nodes` and `sparse_edge_mutations`. Start with the former's exclusion of child no-data sites. Extract a common ordered candidate iterator over Fitch substitutions, explicit parent and child profiles, sparse fixed-mode corrections and ambiguous leaf positions. Deduplicate by position. Avoid adding whole unknown runs.
- Resolve each candidate using the correct local parent and child references. For missing children skip the substitution regardless of the local posterior mode. For a compatible ambiguous tip use the constrained posterior or the Fitch choice. Test a parent correction followed by a missing child and a parent correction followed by a determined child.
- Audit whether stored ML estimates survive optimization and topology edits and whether they include all output changes. Reuse them only where valid. Otherwise share the derivation function and recompute after final topology changes. Keep Fitch edge events available to likelihood evaluation. Check inserted letters against the resolved child, since substitutions across gaps are excluded.
- Use the same root-and-edits interface for Fitch and marginal output. Derive Fitch output from its own chosen states. Avoid converting Fitch through marginal inference or keeping a second full sequence per node. Inspect the existing Fitch node sequence storage separately before removing it.
- Retain exact fixed-mode handling for supported sites initially. Measure the Hamming distance between the Fitch reference and resolved calls on jointly determined positions. A large disagreement is a diagnostic for the sparse regime. Never truncate supported changes to meet a sparsity budget.

Acceptance requires replaying edits to recover the resolved sequence of every node, no edits inside unknown subtrees, and unchanged inference statistics.

### 4. Materialize only requested sequences and restore observations at the boundary

Files include `ancestral/partition.rs`, `partition/alignment_sequences.rs`, `partition/marginal/reconstruction.rs`, `partition/marginal/sparse/reconstruct.rs` and `seq/mutation.rs`.

- Add one preorder writer per partition using the existing schedule and inheritance. Start with a resolved root. Copy the parent or reuse its buffer for the last child, then apply edge edits. Release buffers after the last participating child. Keep an unmasked parent available to all children.
- Apply a leaf overlay to the emitted sequence when imputation is disabled. Restore unknown ranges and original ambiguity symbols. Preserve gaps in both modes. Skip excluded leaves when no sink needs their sequence. Keep a separate path replay for a single requested node.
- Move the imputation flag to output options for deterministic reconstruction. Request both output modes from one inference result, in either order. A mutation-only request may retain the required root but must not materialize descendant sequences. Check split alignments and partition-specific leaves.
- Preserve ambiguity scores and explicitly requested posterior queries. Remove `LeafDowns` or retained parent messages only once their remaining users have equivalent data. Keep dense and sampled paths as independent references during migration.

### 5. Separate observation reporting from evolutionary events

Files include `partition/{result,assembly,alignment_sequences}.rs`, `seq/mutation.rs`, `homoplasy/`, `packages/app-output/src/` and `packages/app-commands/src/`.

- Expose inferred edits and a sparse view of leaf observations in the result. Share or move the original ranges into the result when the partition goes out of scope. Avoid copying internal coverage into output. Preserve track and alignment coordinates.
- Provide one reporting iterator that merges inferred edits and observation positions in order. If an observed symbol masks a resolved substitution, emit at most one parent-to-observed call. Preserve current filtering for unknowns, ambiguous characters, gaps and internal bridging. When imputing, use resolved calls.
- For mutation-only reporting that explicitly requests unknown letters, obtain parent letters by sparse path lookup over requested spans. If writing sequences, reuse the available parent buffer. Expanding a million requested site labels necessarily costs a million output operations. Do not allocate a million mutation objects first.
- For split alignments map coordinates before merging, so adjacent positions from separate codon partitions are handled together. Verify Newick comments, Augur, Auspice, MAT, amino-acid output, homoplasy and branch counts. Keep the current compact `UnknownRun` adapter until these consumers can read the new view. Remove the public variant in a distinct API change and document migration for exhaustive matches.

Acceptance requires equivalent serialized calls under the agreed output policy and no observation-only changes in inferred mutation counts. Compare actual serialized labels, not just two code paths sharing the same iterator.

### 6. Retire redundant probabilistic state with evidence

- Trace `SparseNodeState.outside`, `outside_variables` and `outside_groups` through `forward.rs`, `attach.rs` and `walk.rs`. Stop consulting propagated missing-site modes when deriving deterministic changes.
- Keep the outside information needed to score a new attachment that brings data into a currently missing subtree. Compare each proposed removal against rebuilding the regrafted tree. Retain or lazily compute exact distributions for posterior queries and sampling.
- Remove redundant flags, caches and special cases only after each consumer has migrated. Keep the interval sweep and shared fixed-profile layouts. Avoid adding a parallel set of permanent sequence maps.

## Validation and release comparison

Run the focused tests after each change, then the full affected library and output suites plus Clippy. Include `test_sparse_mutations_prop`, `test_group_profiles`, `test_missing_data`, `test_globally_missing`, `test_transition_counts_dense_sparse`, `test_pipeline_split_alignment`, `test_attach`, rerooting and regraft tests. Test a small compensated change to the parsimony reference with unique posterior modes. Where modes tie, compare probabilities and the allowed state set.

Add a scaling test that extends unknown runs while preserving boundaries and local variation. Assert that explicit profile and inferred edit counts remain bounded and mutation-only output without unknown labels performs no descendant sequence materializations. Allow the root, input storage and requested sequence output to scale with alignment length.

Compare release builds directly with `fe82c9853`. Use deterministic synthetic inputs with 512 tips, 12,000 sites, four differences per tip, balanced and 64-way roots, complete and partially missing data, one and four threads. Repeat the previous six unknown and two gap runs of 180 sites per tip. Alternate builds over ten measured runs after warm-up. Separately time inference, mutation-only output and full sequence streaming, with and without observation restoration. Report median elapsed time, variation, peak RSS and output volume. The previous reporting-enabled run with missing data used about 32–33 MiB peak RSS. Reproduce it locally before attributing differences to the new design.

## First review boundary

Land phases 1–3 together with tests for the inheritance rule. Review the resolved edit stream and its replay before changing public output types. Then migrate output and remove dead state in separate changes. The first review should establish whether a single sparse edit stream suffices for both methods and whether any retained outside state is used solely for deterministic calls.

## Phase 8 — Leaner Fitch construction from an alignment

### 8.1 Measure the available saving

Start with the ordinary alignment path in `partition/fitch/passes.rs`. The caller already owns all leaf sequences. Attachment moves them out of `NodeSeqInput` and the backward pass allocates a sequence for each internal node. The forward pass uses both generations. Fitch output discards nonroot sequences in `ancestral/plan.rs`, and sparse marginal conversion keeps only the root sequence. Check other callers, especially model estimation, before changing the lifetime of a sequence. Leave the compressed sample builder and dense callers alone initially.

For N leaves, I internal nodes and L bytes per row, dense sequence payload currently reaches roughly (N + I)L. With materialized input the floor is NL. Even perfect reuse can therefore save at most about half the row bytes on a binary tree and one row on a star. The fraction of process memory saved can be much smaller.

Measure live sequence capacities, sparse state bytes, peak RSS and elapsed time at input completion, attachment, backward and forward peaks, and conversion. Include other live partitions and parallel workers. First check whether the process peak actually occurs during Fitch construction. Stop here if eliminating internal rows would barely move it.

### 8.2 Fold completed subtrees in the existing backward pass

Use the existing schedule and partition inheritance. All leaves are available by key, so alignment order is immaterial. Inspect ownership in `scan_up` first. A parent must be able to consume completed child buffers after their last read. Avoid changing the generic scheduler for this experiment.

1. Compute the parent with the existing range, disagreement and state-set routines. Keep all children of a polytomy together to preserve plurality and ties.
2. Before releasing child rows, retain the information needed to replay each child from a resolved parent. Keep existing state sets, unknown and gap ranges, indel decisions and observation metadata. At parent-variable sites retain fixed child letters that cannot be recovered from child sets. Include letters exposed by an insertion if the parent lacks a usable reference. Check these cases against the existing forward routines. Never expand unknown runs into site records.
3. Drop the child rows as soon as the parent summary is complete. Keep one full row at each completed subtree root until its parent consumes it. Initially allow one fresh parent allocation per active merge. Only recycle a child buffer if profiling warrants the additional aliasing and initialization logic.

Measure the retained edge data separately. A high-degree parent with many variable sites can make a list per child more expensive than dense rows. Prefer a shared position list and compact letters if this is material. Reject the design if it needs a second general sequence representation to break even.

### 8.3 Resolve downward and release scratch space

Resolve the root as today. Try a parent copy per active child, restoring fixed exceptions and resolving child state sets with the existing tie policy. Reuse the current substitution, indel and composition routines. Preserve inherited letters under missing ranges and distinguish them from observed gaps. Emit final edge edits once and release temporary exceptions. Keep the root for output.

Check the maximum number of simultaneously live parent copies on deep trees and wide parallel traversals. A recursive copy per depth can lose the entire saving on a ladder. If necessary, evaluate the existing enter/leave traversal in `build/fitch_partition.rs` for replay with one mutable sequence and reversible edits. Avoid maintaining two independent Fitch resolution algorithms.

### 8.4 Decide whether to keep it

Compare against `8200bd6e7` on identical inputs. Require exact agreement for root sequence, chosen states, substitutions, indels including inserted letters, compositions, restored and imputed sequences, and sparse conversion. Include ambiguous ties, a fixed child under an unresolved parent, all-missing subtrees, overlapping gap and unknown ranges, and partition-specific inheritance. Shuffle input rows and reverse sibling arrival order without changing tree order.

Use the phase 7 synthetic workloads plus a ladder and a star. Measure release time and peak RSS with one and four threads, including input loading. Report the row high-water mark and replay storage separately. Keep the change only if the end-to-end saving justifies the extra state and traversal cost. Retain the current implementation if savings are confined to scratch counters or require substantial duplication.

### 8.5 Optional streaming experiment

Only revisit ingestion if the input floor dominates and the caller can relinquish rows as they arrive. Map names to leaves and count pending inherited children per parent. On completing a subtree, propagate upward while the next parent is ready. Preserve duplicate, missing and unknown name checks. Compare tree-ordered, shuffled and deliberately interleaved input. With one leaf of each sibling pair arriving first, no pair can collapse for half the alignment. A star may retain every row. Do not require sorted input or promise a depth-only memory bound.
