# Sparse and dense marginal reconstruction disagree on some internal-node residues near gaps and unknown characters

> [!WARNING]
> **Needs review.** These comparisons predate the [resolved history](../reports/sparse-resolved-history.md) and the use of inferred letters for indel output. Repeat both comparisons on the current revision. At each differing internal site first check for residue evidence below the node. Where none exists, sparse reconstruction inherits the resolved parent letter even if propagation alone would change the marginal mode. Compare profiles separately from emitted letters there. At sites with data, trace any unexplained differences as described below.

## Symptom

For the same tree and alignment, the sparse and dense marginal backends reconstruct different residues at a few positions of internal nodes. Every known difference lies at a position or in a stretch where many leaves carry gaps or unknown characters. On data without gaps and unknown characters the two backends agree (see "Simulated data").

`ancestral --method-anc=marginal` with each `--representation`, release build of commit `d5c930c2c`, `ancestral.sequences.fasta` of the two runs compared position by position over the internal nodes:

| Dataset                                 | Internal nodes | Nodes that differ | Positions that differ |
| --------------------------------------- | -------------- | ----------------- | --------------------- |
| `data/rsv/a/20`, default model and JC69 | 18             | 0                 | 0                     |
| `data/dengue/100`                       | 98             | 0                 | 0                     |
| `data/sc2/2844`                         | 1951           | 54                | 2                     |

On `data/sc2/2844`, 0-based position 43 is `T` in sparse and `C` in dense on 40 nodes (for example `NODE_0000969` to `NODE_0000973`), and position 21986 is `A` in sparse and `G` in dense on 14 nodes. Both backends place every gap and unknown character at the same positions ([kb/decisions/ancestral-dense-gap-rule-observed-leaf-gaps.md](../decisions/ancestral-dense-gap-rule-observed-leaf-gaps.md)), so the differences are canonical states only. With `--ambiguity-threshold=0.2` ([kb/decisions/ambiguity-report-of-plausible-states.md](../decisions/ambiguity-report-of-plausible-states.md)), both backends write the same 328 ambiguity codes on `data/dengue/100`.

The ignored test `test_dense_sparse_homoplasy_statistics_agree_with_gaps_and_unknown_characters` in [`packages/app-commands/src/commands/homoplasy/__tests__/test_dense_sparse.rs`](../../packages/app-commands/src/commands/homoplasy/__tests__/test_dense_sparse.rs) runs `homoplasy --model=jc69 --method-anc=marginal` on `data/rsv/a/20` with each backend. The substitution lists agree; the test fails on the content of three indels, which the two backends reconstruct differently:

- `ins:2299-2299`: `G` in dense, `A` in sparse
- `del:5435-5506`: dense `GAGGAAACCCTCCACTCAACCACCTCCGAAGGCTATCCAAGCCCATCACAAGTCTACACAACATCCGGTCAA`, sparse `GAGCAAACCCCCCACTCAACCACCCCCGAAGGCCATCCAAGCCCACCACAAGTCCACACAACATCCGGTCAA`
- `del:5507-5543` (on two branches): dense `GAGGAAACCCTCCATTCAACCTCCTCCGAAGGCAATA`, sparse `GAGGAGACCCTCCATTCAACCTCCTCCGAAGGCAATA`

The `ancestral` FASTA of the same data has no difference, so the residues that differ are residues inside the deleted or inserted stretches that the written sequences do not show.

> [!IMPORTANT]
> **Investigation required.** Find which residues of which node give the indel content of `homoplasy` on `data/rsv/a/20` (`ins:2299` and the deletions at 5435 to 5543), and whether the two backends compute those residues from the same messages.

## Reproduction

```bash
./dev/docker/run just r treetime ancestral --method-anc=marginal --representation=sparse --tree=data/sc2/2844/tree.nwk --alignment=data/sc2/2844/aln.fasta.xz --output-all=tmp/residues/sparse
./dev/docker/run just r treetime ancestral --method-anc=marginal --representation=dense --tree=data/sc2/2844/tree.nwk --alignment=data/sc2/2844/aln.fasta.xz --output-all=tmp/residues/dense
```

Compare `ancestral.sequences.fasta` of the two runs position by position.

## Simulated data

`test_prop_marginal_dense_sparse_simulated_agree_on_states` [`packages/treetime/src/ancestral/__tests__/test_prop_marginal_dense_sparse_simulated.rs`](../../packages/treetime/src/ancestral/__tests__/test_prop_marginal_dense_sparse_simulated.rs) reconstructs data from the simulation generator (`arb_simulated_case()`: coalescent trees of 6 to 20 tips, a random GTR, 300 to 1500 sites, no gaps or unknown characters) and asserts that the most likely state of every internal node is the same in both backends at every site where the two largest dense posterior probabilities differ by more than `1e-3`. With the backward pass folding only above 1 - 1e-15, the test passed 24 seeds of 64 cases each and the two cases of its regression file; with the fold at 1 - 1e-4 it failed. It passes with the relative fold of [kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md) and runs in every test run with a fixed seed.

## Impact and scope

The sparse backend is the default. Dense and sparse are independent representations of the same model, so a differing residue means that at least one of them deviates from the marginal maximum a posteriori state. Downstream consumers see different internal sequences, mutations, and indel content depending on `--representation`, at positions where many leaves have no data.

## Root cause

Not established. Leads:

- The forward pass folded a variable position into the shared profile of its state when its posterior peak exceeded 1 - 1e-4. The relative fold of [kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md) replaced this rule; the residues have not been compared again since
- The sparse messages of gapped data (the node identity now holds on gapped data): position 43 of `data/sc2/2844` lies in the 5' region where many leaves carry unknown characters

## Fix approach

Trace one differing position (`data/sc2/2844`, `NODE_0000969`, 0-based position 43) through both backends, compare the dense posterior with the sparse variable or fixed profile at that node, and identify which backend deviates from the marginal posterior. Enable the ignored `homoplasy` test once the backends agree.

## Related issues

The sparse backend is the default of every run ([N-representation-infer-dense-stub.md](N-representation-infer-dense-stub.md)), and the dense backend is its independent oracle. These issues show the two backends disagreeing on default settings and may share one cause.

- [H-timetree-sparse-dense-node-times-differ.md](H-timetree-sparse-dense-node-times-differ.md)
- [kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md): below the root, the threshold fold folded sites where a child disagrees with the node; the exact bitwise rule left the internal residues of `ancestral --method-anc=marginal --representation=sparse` on `data/rsv/a/20` and `data/mpox/clade-ii/500` unchanged
