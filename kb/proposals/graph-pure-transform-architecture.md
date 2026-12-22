# Pure transform architecture for graph traversals

Each pass borrows or takes ownership of typed input and returns typed output. Topology stays read-only during a pass and can change between passes.

Status: **proposal awaiting approval**. The sections below describe the current code, proposed design choices, and required validation. They do not authorize implementation.

## Motivation

The graph carries topology only, and inference stages exchange value maps keyed by node and edge identity ([kb/decisions/graph-topology-only-value-pipeline.md](../decisions/graph-topology-only-value-pipeline.md)). Some stages still return results through mutable arguments. `fn optimize_edge_lengths` [packages/treetime/src/optimize/dispatch.rs#L45-L118](../../packages/treetime/src/optimize/dispatch.rs#L45-L118) writes optimized lengths into a `&mut EdgeMap<Option<f64>>`.

Per-command result types collect the outputs of all stages. `struct TimetreeOutput` [packages/treetime/src/timetree/pipeline.rs#L319-L335](../../packages/treetime/src/timetree/pipeline.rs#L319-L335) holds the graph, the clock model, the partitions, the node dates and the derived maps in one value. Stage-specific types could express which stage produces each result.

The reference implementation also stores inference results as node attributes. <a id="cite-1a"></a>[Sagulenko et al. 2018](https://doi.org/10.1093/ve/vex042) [[1](#ref-1)] describes TreeTime. Reference behavior and storage details must be checked in its source before using them as implementation requirements.

A pure transform API declares each pass's input and output types. Temporary inference data belongs to the pass or its returned result.

The functional form matches how the algorithm is defined. Marginal reconstruction is the <a id="gloss-use-3"></a>sum-product algorithm <sup>[3](#gloss-3)</sup> on a tree <a id="cite-2a"></a>[Höhna et al. 2014](https://doi.org/10.1093/sysbio/syu039) [[2](#ref-2)], and Felsenstein pruning <a id="cite-3a"></a>[Felsenstein 1981](https://doi.org/10.1007/BF01734359) [[3](#ref-3)] computes each node's <a id="gloss-use-1"></a>conditional likelihood vector <sup>[1](#gloss-1)</sup> as a pure function of its children's:

$$L_u(s) = \prod_{c \,\in\, \mathrm{ch}(u)} \sum_{s'} P(s \to s' \mid t_{uc}) \, L_c(s')$$

where:

- $L_u(s)$: likelihood of the subtree below node $u$ given state $s$ at $u$
- $\mathrm{ch}(u)$: children of node $u$
- $P(s \to s' \mid t_{uc})$: substitution probability along the branch of length $t_{uc}$
- $t_{uc}$: branch length from $u$ to child $c$

The backward pass computes subtree likelihoods. The forward pass combines them with evidence from outside each subtree to compute node posteriors. These equations describe data dependencies. They do not prescribe buffer ownership or verify the proposed implementation.

## Design dimensions

### Pipeline type staging

The marginal passes already return `MarginalBackward` and `MarginalForward` (`packages/treetime/src/partition/marginal/shared/update.rs`). Distinct node types per stage, `FitchBackwardOutput -> FitchForwardOutput -> MarginalBackwardOutput -> MarginalForwardOutput`, give each type exactly the fields that stage produces and a compile-time guarantee that downstream code cannot read a field an upstream pass has not written.

An owned input can supply buffers for a stage output when no downstream consumer needs the old contents. For example, the profile assignment in [packages/treetime/src/partition/marginal/shared/pass.rs#L239](../../packages/treetime/src/partition/marginal/shared/pass.rs#L239) replaces a whole value. Measure allocations and peak memory for each proposed layout.

### Partition storage layout

Node and edge data live in `NodeMap` and `EdgeMap` (`KeyMap` in `packages/treetime-graph/src/key_map.rs`): a `Vec<Option<_>>` indexed by key, with $O(1)$ lookup and empty slots for absent nodes, matching the graph's `Vec<Option<>>`. Its memory use depends on the largest allocated key, including removed nodes. A per-field <a id="gloss-use-2"></a>structure-of-arrays <sup>[2](#gloss-2)</sup> layout would store each field contiguously; compare numerical-kernel access patterns before choosing it over one map of records.

### Topology mutation strategy

Use an immutable topology index between topology changes. A topology change produces an updated index and records added keys, removed keys, and changed connections. Surviving keys retain their identity, but their adjacency and dependent inference results can change. Payload stores must update their entries and invalidate affected results before the next pass.

## Traversal generalizations

The inference passes share a dependency order, but their numerical operations and forward passes differ.

A shared driver must account for how each pass removes a child's contribution. Marginal inference needs the <a id="gloss-use-4"></a>cavity distribution <sup>[4](#gloss-4)</sup>. Clock regression subtracts moments. Fitch resolves states without removing a contribution.

Compare the callback requirements of clock regression and marginal inference before extracting a shared numerical driver. Keep separate callbacks if a common interface requires pass-specific conditionals. Scheduling is already separate: `fn GraphSchedule::scan_up` and `fn GraphSchedule::scan_down` accept a per-node step closure [packages/treetime-graph/src/schedule_scan.rs#L18-L68](../../packages/treetime-graph/src/schedule_scan.rs#L18-L68). Any replacement schedule must preserve dependencies and be measured on balanced and unbalanced trees.

Changing payload ownership leaves the parent-child dependency chain unchanged. Deep caterpillar trees therefore retain a long serial dependency path, although reduced payload-access costs could still improve runtime. Reassociating edge operations or batching dense tensor operations would require separate algorithm analysis and approval.

## Prior art

The recurring architecture in high-performance phylogenetics engines separates a topology index from per-node numeric data held in an index-addressed buffer pool. The Phylogenetic Likelihood Library stores conditional likelihood vectors, transition matrices, and scaling buffers in arrays owned by the partition object, while the tree nodes carry only integer handles (`clv_index`, `pmatrix_index`, `scaler_index`) <a id="cite-4a"></a>[Flouri et al. 2015](https://doi.org/10.1093/sysbio/syu084) [[4](#ref-4)].

RAxML-NG builds on that library and reuses stored vectors across branch-length trials and rerootings by recomputing only the vectors on the changed path <a id="cite-5a"></a>[Kozlov et al. 2019](https://doi.org/10.1093/bioinformatics/btz305) [[5](#ref-5)].

BEAGLE has no tree data structure at all: the client issues an ordered sequence of operations over integer-indexed partial-likelihood buffers <a id="cite-6a"></a>[Ayres et al. 2019](https://doi.org/10.1093/sysbio/syz020) [[6](#ref-6)].

IQ-TREE attaches partial-likelihood vectors to directed edges drawn from a central pool, which maps onto marginal up-and-down messages where each direction of an edge carries one message <a id="cite-7a"></a>[Nguyen et al. 2015](https://doi.org/10.1093/molbev/msu300) [[7](#ref-7)].

Storing per-node numeric data inside node objects is another storage model; the reference implementation decorates tree nodes with attributes mutated during traversal and documents that they must be updated after every topology change <a id="cite-1b"></a>[Sagulenko et al. 2018](https://doi.org/10.1093/ve/vex042) [[1](#ref-1)], which requires explicit invalidation when topology changes.

The Rust ecosystem uses the same topology-core-plus-side-table pattern outside phylogenetics. petgraph stores weights inline but exposes an integer `NodeIndex`, and the idiomatic external-data pattern keeps per-node data in a parallel structure indexed by that key [[doc](https://docs.rs/petgraph/latest/petgraph/graph/struct.NodeIndex.html)].

The Rust compiler defines typed indices with `newtype_index!` and keeps computed data in parallel `IndexVec` side tables [[doc](https://doc.rust-lang.org/nightly/nightly-rustc/rustc_index/macro.newtype_index.html)], and rust-analyzer pairs an `Arena<T>` of elements with an `ArenaMap` of computed data keyed by the same handle [[doc](https://rust-lang.github.io/rust-analyzer/la_arena/struct.ArenaMap.html)]. Separate component arrays offer another storage comparison. Their suitability depends on the access patterns of each tree pass.

Side tables must preserve key identity and track removal. The current graph leaves empty slots and appends new keys, so removal does not renumber surviving entries or reuse a removed key. A stale key can still refer to a removed entry. If key reuse is proposed, it needs a separate stale-key detection policy.

## Impact

The design must account for result-application cost, stage-specific types, and peak memory while inputs and outputs coexist. Profiling must establish whether allocation or keyed lookups limit runtime. Whole-value assignments in the current code do not predict allocation cost in the proposed design.

## Migration and validation plan

Before implementation, resolve the open design choices and approve a behavior-preserving target. Validation must cover:

- **Runtime and memory**: measure payload access, keyed lookup, allocation, and peak memory on `sc2/5100` and `dengue/2000`. Compare balanced and unbalanced trees across thread counts
- **Storage and topology**: test stable keys, removed entries, changed connections, and invalidation of dependent results
- **Callback contracts**: compare clock regression, which uses moment accumulation and subtraction, with marginal and dating passes, which also require normalization and contribution removal
- **Shared driver suitability**: retain separate numerical callbacks where their contracts differ. Share dependency scheduling independently of numerical operations

Convert all consumers of the approved API and verify each command before completing the change. Use reference comparisons where a valid counterpart exists, analytical and invariant tests for numerical correctness, and integration tests for command behavior. Compare outputs across thread counts with a fixed traversal order. A numerical divergence above $10^{-6}$ is a defect under project rules. This threshold does not authorize smaller unexplained differences or replace tighter test-specific tolerances.

Preserving behavior is an acceptance requirement, not a consequence of calling the change a refactor. Investigate every observed divergence and obtain approval before changing scientific behavior or reference parity.

## Open questions

- Index scheme for messages: keying per node versus per directed edge. Marginal up-and-down messages fit per-directed-edge storage, as IQ-TREE does; deciding this precedes moving the message buffers
- Buffer reuse across rerooting and optimization: a persistent index-addressed pool that recomputes only the changed path (as libpll and IQ-TREE do) versus allocate-fresh per pass. Compare reuse and invalidation costs with allocation cost

## Related documents

- [kb/decisions/graph-based-phylogenetic-representation.md](../decisions/graph-based-phylogenetic-representation.md): the directed-graph topology model and DAG-support rationale
- [kb/decisions/graph-topology-only-value-pipeline.md](../decisions/graph-topology-only-value-pipeline.md): topology-only graph, inference data in key-addressed value maps
- [kb/decisions/partition-system-architecture.md](../decisions/partition-system-architecture.md): separation of topology from per-partition state and trait-based dispatch
- [kb/decisions/sequence-representation-dense-sparse.md](../decisions/sequence-representation-dense-sparse.md): dense and sparse duality and representation choices
- [kb/algo/graph.md](../algo/graph.md): traversal algorithms, path finding, edge contraction
- [kb/issues/N-core-command-module-shared-ops-entanglement.md](../issues/N-core-command-module-shared-ops-entanglement.md): cross-command coupling that cleaner data flow would reduce
- [kb/proposals/optimize-convergence-and-robustness.md](optimize-convergence-and-robustness.md): the refinement loop where graph and partition data flow bidirectionally
- [kb/proposals/parallelize-multi-partition-marginal-reconstruction.md](parallelize-multi-partition-marginal-reconstruction.md): multi-partition parallelism, relevant to the nested-parallelism concern

## Glossary

1. <a id="gloss-1"></a> **Conditional likelihood vector (CLV).** Per site and per node, the probability of the observed data in that node's subtree given each possible ancestral state; the array that Felsenstein pruning computes and that high-performance engines store in indexed buffer pools ([Felsenstein 1981](https://doi.org/10.1007/BF01734359) [[3](#ref-3)]). [Return](#gloss-use-1)
2. <a id="gloss-2"></a> **Structure-of-arrays (SoA).** A memory layout that stores each field of a record in its own contiguous array, rather than storing whole records contiguously, so a pass touching one field reads it with a sequential, vectorizable access pattern. [Return](#gloss-use-2)
3. <a id="gloss-3"></a> **Sum-product algorithm.** On a tree, the two-pass message-passing algorithm that computes the marginal of a product of factors, inward then outward; Felsenstein pruning is its phylogenetic instance ([Höhna et al. 2014](https://doi.org/10.1093/sysbio/syu039) [[2](#ref-2)]). [Return](#gloss-use-3)
4. <a id="gloss-4"></a> **Cavity distribution.** In belief propagation, a node's accumulated evidence with its own outgoing contribution removed, so a message flowing back into the node is not counted twice. [Return](#gloss-use-4)

## References

1. <a id="ref-1"></a> Sagulenko, Pavel, Vadim Puller, and Richard A. Neher. 2018. "TreeTime: Maximum-Likelihood Phylodynamic Analysis." _Virus Evolution_ 4(1):vex042. https://doi.org/10.1093/ve/vex042 [Return to citation 1](#cite-1a) [Return to citation 2](#cite-1b)
2. <a id="ref-2"></a> Höhna, Sebastian, et al. 2014. "Probabilistic Graphical Model Representation in Phylogenetics." _Systematic Biology_ 63(5):753-771. https://doi.org/10.1093/sysbio/syu039 [Return](#cite-2a)
3. <a id="ref-3"></a> Felsenstein, Joseph. 1981. "Evolutionary Trees from DNA Sequences: A Maximum Likelihood Approach." _Journal of Molecular Evolution_ 17:368-376. https://doi.org/10.1007/BF01734359 [Return](#cite-3a)
4. <a id="ref-4"></a> Flouri, Tomáš, et al. 2015. "The Phylogenetic Likelihood Library." _Systematic Biology_ 64(2):356-362. https://doi.org/10.1093/sysbio/syu084 [Return](#cite-4a)
5. <a id="ref-5"></a> Kozlov, Alexey M., et al. 2019. "RAxML-NG: A Fast, Scalable and User-Friendly Tool for Maximum Likelihood Phylogenetic Inference." _Bioinformatics_ 35(21):4453-4455. https://doi.org/10.1093/bioinformatics/btz305 [Return](#cite-5a)
6. <a id="ref-6"></a> Ayres, Daniel L., et al. 2019. "BEAGLE 3: Improved Performance, Scaling, and Usability for a High-Performance Computing Library for Statistical Phylogenetics." _Systematic Biology_ 68(6):1052-1061. https://doi.org/10.1093/sysbio/syz020 [Return](#cite-6a)
7. <a id="ref-7"></a> Nguyen, Lam-Tung, et al. 2015. "IQ-TREE: A Fast and Effective Stochastic Algorithm for Estimating Maximum-Likelihood Phylogenies." _Molecular Biology and Evolution_ 32(1):268-274. https://doi.org/10.1093/molbev/msu300 [Return](#cite-7a)
