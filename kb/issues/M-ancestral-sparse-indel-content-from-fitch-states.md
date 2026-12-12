# Sparse marginal mutations take the indel content from the Fitch states

With `--method-anc=marginal`, the sparse backend reports the substitutions of an edge from the marginal sequences of its two ends, but the residues of its insertions and deletions from the Fitch sequences. Dense reports both from the marginal sequences. Where the marginal state of a residue inside an indel differs from its Fitch state, the indel content of the edge mutations differs between the representations, for example in the `homoplasy` statistics. The indel positions and counts agree; only the residue strings differ.

## Mechanism

- The Fitch pass resolves the indels of each edge from the Fitch sequences of parent and child and stores them in `edge.indels` [packages/treetime/src/partition/fitch/passes.rs#L295-L318](../../packages/treetime/src/partition/fitch/passes.rs#L295-L318)
- `fn resolve_indels_forward()` copies the parent residues into a deletion and the child residues into an insertion [packages/treetime/src/seq/indel.rs#L273-L300](../../packages/treetime/src/seq/indel.rs#L273-L300)
- Sparse marginal mutations combine the substitutions between the marginal endpoint sequences with these stored Fitch indels, `partition.obs_edges[&edge_key].indels` [packages/treetime/src/partition/marginal/sparse/mutations.rs#L59](../../packages/treetime/src/partition/marginal/sparse/mutations.rs#L59)
- Dense assigns the marginal sequence of an internal node before it resolves the indels of its edge [packages/treetime/src/partition/marginal/shared/pass.rs#L520-L531](../../packages/treetime/src/partition/marginal/shared/pass.rs#L520-L531), so its indel content comes from the marginal sequences

## Evidence

Star tree `(x:0.5,y:0.01,z:0.2)R;`, one column, `x` = `A`, `y` = `G`, `z` = `-`. Both root posteriors give `G` the probability 0.97642. `homoplasy --method-anc=marginal --model=jc69 --model-params=mu=1 --gap-fill=none` reports the deletion on the edge to `z` as `del:1-1:G` in dense and `del:1-1:A` in sparse (reproduced at commit `1ae952278`). `A` is the Fitch state of the root.

On `data/rsv/a/20` with JC69, the `ancestral` FASTA files of the two representations are byte-identical, and `homoplasy` differs only in the content of three indels:

- `ins:2299-2299`: `G` in dense, `A` in sparse
- `del:5435-5506`: dense `GAGGAAACCCTCCACTCAACCACCTCCGAAGGCTATCCAAGCCCATCACAAGTCTACACAACATCCGGTCAA`, sparse `GAGCAAACCCCCCACTCAACCACCCCCGAAGGCCATCCAAGCCCACCACAAGTCCACACAACATCCGGTCAA`
- `del:5507-5543` (on two branches): dense `GAGGAAACCCTCCATTCAACCTCCTCCGAAGGCAATA`, sparse `GAGGAGACCCTCCATTCAACCTCCTCCGAAGGCAATA`

A trace of the sparse run shows that each differing residue is a residue of the source end of the indel where the Fitch state differs from the marginal state (1-based positions):

| Indel           | Branch to      | Source of the content | Fitch to marginal state                                        |
| --------------- | -------------- | --------------------- | -------------------------------------------------------------- |
| `ins:2299`      | `NODE_0000012` | child `NODE_0000012`  | `A` to `G` at 2299                                             |
| `del:5435-5506` | `NODE_0000003` | parent `NODE_0000002` | `C` to `G` at 5438; `C` to `T` at 5445, 5459, 5468, 5480, 5489 |
| `del:5507-5543` | `KJ643565`     | parent `NODE_0000015` | `G` to `A` at 5512                                             |

A probe that keeps the sparse folding, ranges, and branches unchanged and copies only the indel content from the marginal endpoints makes the sparse `homoplasy` output of `data/rsv/a/20` and of the one-column case byte-identical to dense. The table and this `data/rsv/a/20` result come from one traced probe run and were not repeated.

## Reproduction

Write the tree `(x:0.5,y:0.01,z:0.2)R;` and the alignment (`>x` `A`, `>y` `G`, `>z` `-`) to files, then compare the deletion in the two outputs:

```bash
./dev/docker/run just r treetime homoplasy --method-anc=marginal --model=jc69 --model-params=mu=1 --gap-fill=none --representation=dense --tree=<tree.nwk> --alignment=<aln.fa> --output-homoplasy-stats=<dir>/dense.json
./dev/docker/run just r treetime homoplasy --method-anc=marginal --model=jc69 --model-params=mu=1 --gap-fill=none --representation=sparse --tree=<tree.nwk> --alignment=<aln.fa> --output-homoplasy-stats=<dir>/sparse.json
jq -r '.indels.all.ranked[].mutation' <dir>/dense.json <dir>/sparse.json
```

The ignored test `test_dense_sparse_homoplasy_statistics_agree_with_gaps_and_unknown_characters` in [`packages/app-commands/src/commands/homoplasy/__tests__/test_dense_sparse.rs`](../../packages/app-commands/src/commands/homoplasy/__tests__/test_dense_sparse.rs) runs `homoplasy --model=jc69 --method-anc=marginal` on `data/rsv/a/20` with each backend and fails on the three indels above.

## Fix direction

Take the content of the sparse marginal indels from the marginal sequences of the edge ends, as dense does: the parent residues for a deletion and the child residues for an insertion. Validation: the one-column case gives `del:1-1:G` in both representations, and the ignored `homoplasy` test passes and runs again.

## Related issues

- [H-ancestral-sparse-dense-internal-residues-diverge.md](H-ancestral-sparse-dense-internal-residues-diverge.md): internal residues that differ between the representations, a separate cause (the forward fold)
