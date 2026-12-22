# Codon substitution models are not implemented

TreeTime has no codon substitution model. Consistent nucleotide and amino-acid outputs do not need one ([M-ancestral-aa-outputs-disagree-with-translated-nucleotide-outputs.md](M-ancestral-aa-outputs-disagree-with-translated-nucleotide-outputs.md)), but a codon model knows the genetic code: no history passes through a stop codon, and ω separates synonymous from nonsynonymous rates. Codon models fit RNA-virus genes better than nucleotide models; no study shows better ancestral states at viral divergence. Evidence: section "Evidence on codon substitution models" of [kb/reports/codon-aware-ancestral-reconstruction.md](../reports/codon-aware-ancestral-reconstruction.md#evidence-on-codon-substitution-models).

## Fix direction

[kb/proposals/codon-aware-ancestral-reconstruction.md](../proposals/codon-aware-ancestral-reconstruction.md) (axes 7 to 11) recommends an opt-in codon partition kind:

- **Model**: MG94xREV with one global ω, CF3x4 frequencies, and maximum-likelihood ω, GTR exchangeabilities and relative rate $\mu_c$, started from parsimony counts. No MG94 with F61 frequencies, which equals MG94 with F3x4
- **Units**: the generator normalized to one expected nucleotide substitution per nucleotide site, branch length $t = 3 \mu_c b$, and 3 sites per codon in `total_length`, `one_mutation`, the clock and the partition-rate normalization
- **Partition kind**: a first-class codon partition beside nucleotide partitions, declared by a key of a partition rule of the alignment item, with each coding column in exactly one model; codon model names stay out of the global nucleotide model enum
- **Tip observations**: ambiguous triplets as indicator rows over compatible sense codons; columns where a tip carries a stop codon, the annotated terminal stop codon, and codons that share nucleotides with another CDS stay in the nucleotide partition; partial gaps as missing codons
- **Representation**: sparse only. Before a 61-state run, change the shared per-state profiles of each message and the per-site heap allocations, and test the profile fold of [kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md) at 61 states. Sparse transition counting already accumulates counts per profile pair ([transition_counts.rs#L28-L40](../../packages/treetime/src/partition/marginal/sparse/transition_counts.rs#L28-L40)). Only dense transition counting uses an L by n by n array per edge ([common.rs#L249-L282](../../packages/treetime/src/gtr/infer_gtr/common.rs#L249-L282))
- **Default**: the proposal recommends codon decoding of the nucleotide reconstruction as the default until the benchmark of [N-simulation-substitution-models-nucleotide-only.md](N-simulation-substitution-models-nucleotide-only.md) shows a gain

The section "Pitfalls found in an unmerged prototype" of [kb/reports/codon-aware-ancestral-reconstruction.md](../reports/codon-aware-ancestral-reconstruction.md#pitfalls-found-in-an-unmerged-prototype) lists the errors to avoid (branches 3 times too short, leaf rows of 1/k, erased stop codons, rejected overlaps).

> [!IMPORTANT]
> **Decision required.** Model family and frequencies: MG94xREV with CF3x4 only, GY94 with F61, or both. Tip observation model: columns with tip stop codons in the nucleotide partition, only the stop cell missing (IQ-TREE), or the column dropped (PAML, HyPhy). Whether a codon model ever becomes the default depends on the benchmark.

> [!IMPORTANT]
> **Investigation required.** Sparse 61-state memory (estimated 0.2 to 4 GB) and time (extrapolated to about 6 single-thread minutes on `mpox/clade-ii/2000`) are not measured, and ω identifiability on near-clonal data is not quantified.

## Validation

- MG94xREV with ω = 1 and a test code without stop codons against three codon-position nucleotide partitions with shared exchangeabilities: equal log-likelihoods, and codon posteriors equal to products of per-position posteriors. This also checks the factor 3 of the units
- Enumeration over all internal codon assignments on a tree with 2 or 3 internal nodes
- Matrix properties: rows sum to 0, stationarity, detailed balance, one expected nucleotide change per site per unit time; CF3x4 reproduces the observed per-position frequencies
- Dense against sparse codon runs on small datasets

## Proposed implementation plan

Model family and tip observation model stay open (Decision required above); the plan covers the steps that do not depend on them, then the model step per option.

1. **Measure first** (Investigation required above): estimate the memory and time of a 61-state sparse run from a 20-state amino-acid run scaled by state count, on `mpox/clade-ii/2000` and `rsv/a/2000`, before writing model code
2. **State-count scaling**: make the per-state profiles of the messages fit 61 states
3. **Codon alphabet and observations**: a 61 sense-codon alphabet with ambiguous triplets as indicator rows over compatible sense codons
4. **Partition kind**: a key of a partition rule that declares a codon partition, with each coding column in one model only
5. **Model** per option: MG94xREV with CF3x4 and one global ω; GY94 with F61; or both behind one generator type. Units as listed under "Fix direction"
6. **Decision file** in `kb/decisions/` after approval, because the model changes scientific outputs

Tests: the four items under "Validation" above, in `packages/treetime/src/gtr/__tests__/` and `packages/treetime/src/ancestral/__tests__/`; the oracles are the reduction to three position partitions at ω = 1 and brute-force enumeration over internal codon assignments. Validate with `just check` and `just test-rs`.
