# Sparse and dense marginal reconstruction disagree on some internal-node residues

> [!IMPORTANT]
> **Investigation required.** The measurements predate the current fold and reconstruction rules. Repeat them on the current revision and record how many internal residues still differ. At each differing site first check for residue evidence below the node: where none exists, sparse inherits the resolved parent letter by design ([kb/decisions/ancestral-marginal-sparse-parsimony-chain.md](../decisions/ancestral-marginal-sparse-parsimony-chain.md)), so compare profiles separately from emitted letters there.

## Symptom

For the same tree and alignment, the sparse and dense marginal backends reconstructed different residues at a few positions of internal nodes. In the example datasets, each affected position or its neighbourhood carried gaps or unknown characters in many leaves, but gaps and unknown characters are not necessary: the two-leaf case below has neither.

`ancestral --method-anc=marginal` with each `--representation`, release build of commit `d5c930c2c`, `ancestral.sequences.fasta` of the two runs compared position by position over the internal nodes:

| Dataset                                 | Internal nodes | Nodes that differ | Positions that differ |
| --------------------------------------- | -------------- | ----------------- | --------------------- |
| `data/rsv/a/20`, default model and JC69 | 18             | 0                 | 0                     |
| `data/dengue/100`                       | 98             | 0                 | 0                     |
| `data/sc2/2844`                         | 1951           | 54                | 2                     |

On `data/sc2/2844`, 0-based position 43 was `T` in sparse and `C` in dense on 40 nodes (for example `NODE_0000969` to `NODE_0000973`), and position 21986 was `A` in sparse and `G` in dense on 14 nodes. Both backends place every gap and unknown character at the same positions ([kb/decisions/ancestral-dense-gap-rule-observed-leaf-gaps.md](../decisions/ancestral-dense-gap-rule-observed-leaf-gaps.md)), so the differences are canonical states only. With `--ambiguity-threshold=0.2` ([kb/decisions/ambiguity-report-of-plausible-states.md](../decisions/ambiguity-report-of-plausible-states.md)), both backends wrote the same 328 ambiguity codes on `data/dengue/100`.

## Cause

The measurements above were made while two rules held together:

- `fn combine_messages()` dropped the explicit posterior of a site when the largest probability of **any** state exceeded $1 - 10^{-4}$ and the labels of all incoming messages equalled the site label, so a site whose posterior peaked at a state other than its Fitch state could still be folded into the shared profile of the Fitch state
- Reconstruction started from the Fitch sequence and overwrote only the sites that kept an explicit posterior, so a folded site emitted the Fitch letter

The current sparse forward pass uses two different rules:

- The fold now requires every state of the site profile to match the shared profile within an absolute log ratio of `1e-3` **and** an absolute probability difference of `1e-12` (`fn is_close_profile()` [packages/treetime/src/partition/marginal/sparse/message.rs#L272-L276](../../packages/treetime/src/partition/marginal/sparse/message.rs#L272-L276), limits at [message.rs#L20-L21](../../packages/treetime/src/partition/marginal/sparse/message.rs#L20-L21), rule in [kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md))
- A folded site whose shared profile favours another letter than the Fitch state now emits that letter: `fn fixed_map_changes()` [packages/treetime/src/partition/marginal/sparse/reconstruct.rs#L36-L68](../../packages/treetime/src/partition/marginal/sparse/reconstruct.rs#L36-L68) records one `Sub` per such site, the forward pass stores them in `SparseNodeState::map_changes` ([forward.rs#L85](../../packages/treetime/src/partition/marginal/sparse/forward.rs#L85), [forward.rs#L153](../../packages/treetime/src/partition/marginal/sparse/forward.rs#L153)), and `fn map_seq_sampled()` applies them after the explicit calls ([reconstruct.rs#L85-L89](../../packages/treetime/src/partition/marginal/sparse/reconstruct.rs#L85-L89))

## Evidence

Two-leaf tree `((x:100,y:0.001)P:0.01)Q;`, one site, `x` = `A`, `y` = `G`, JC69, `--model-params=mu=0.01`. The short branch to `y` favors `G` at `P`:

| Run                           | State of `P` | Probabilities of `P` (A, C, G, T)                                  |
| ----------------------------- | ------------ | ------------------------------------------------------------------ |
| Dense                         | `G`          | 8.1e-6, 3.3e-6, 0.9999852274709312, 3.3e-6                         |
| Sparse                        | `A`          | 0.9999958878388492, 1.4e-6, 1.4e-6, 1.4e-6 (shared profile of `A`) |
| Sparse, forward fold disabled | `G`          | 8.1e-6, 3.3e-6, 0.9999852274709312, 3.3e-6                         |

Both backends give `G` at the root `Q`. The binary tree `(n:0.1,(x:100,y:0.001)P:0.01)Q;` with a third leaf `n` = `N` gives the same result. Dense `P` = `G` and sparse `P` = `A` were reproduced on both trees at commit `1ae952278`.

On `data/sc2/2844`, a trace with the substitution model of a full sparse run held fixed, on 44 columns (0-based sites 1 to 43 and 21986), with the branch lengths scaled so that rate times length stays the same on the shorter alignment, gives:

| Position | First differing node | Sparse shared state | Dense most likely state | Sparse with the forward fold disabled | Nodes that differ, before and after |
| -------: | -------------------- | ------------------- | ----------------------- | ------------------------------------- | ----------------------------------: |
|       43 | `NODE_0000969`       | `T`                 | `C` 0.9999852544812007  | `C` 0.9999852544812008                |                               40, 0 |
|    21986 | `NODE_0001676`       | `A`                 | `G` 0.9999478832600185  | `G` 0.9999478832600185                |                               14, 0 |

The parents of these nodes keep explicit entries and agree with dense on the most likely state; each difference starts at the node where sparse switches to the shared profile. This trace was not repeated, and it covers only these 44 columns, so it does not exclude other differences in the full alignment.

## Simulated data

`test_prop_marginal_dense_sparse_simulated.rs > test_prop_marginal_dense_sparse_simulated_agree_on_states` [`packages/treetime/src/ancestral/__tests__/test_prop_marginal_dense_sparse_simulated.rs`](../../packages/treetime/src/ancestral/__tests__/test_prop_marginal_dense_sparse_simulated.rs) reconstructs data from the simulation generator (`arb_simulated_case()`: coalescent trees of 6 to 20 tips, a random GTR, no gaps or unknown characters) and asserts that the most likely state of every internal node is the same in both backends at every site where the two largest dense posterior probabilities differ by more than `1e-3`. It runs 64 cases with a fixed seed. It counts disagreements at gaps of `1e-3` or less separately and excludes them from the assertion.

## Impact and scope

The sparse backend is the default. Dense and sparse are independent representations of the same model, and the measured differences gave downstream consumers different internal sequences and mutations depending on `--representation`. The measured differences all sat at sites where a non-root posterior exceeded $1 - 10^{-4}$ in a state other than its Fitch state, which the current fold and `map_changes` both address.

## Reproduction

Two-leaf case: write the tree `((x:100,y:0.001)P:0.01)Q;` and the alignment (`>x` `A`, `>y` `G`) to files, then run each representation and compare the state of `P` in `ancestral.sequences.fasta`:

```bash
./dev/docker/run just r treetime ancestral --method-anc=marginal --model=jc69 --model-params=mu=0.01 --representation=dense --tree=<pair.nwk> --alignment=<pair.fa> --output-all=<dir>/dense
./dev/docker/run just r treetime ancestral --method-anc=marginal --model=jc69 --model-params=mu=0.01 --representation=sparse --tree=<pair.nwk> --alignment=<pair.fa> --output-all=<dir>/sparse
```

Public dataset:

```bash
./dev/docker/run just r treetime ancestral --method-anc=marginal --representation=sparse --tree=data/sc2/2844/tree.nwk --alignment=data/sc2/2844/aln.fasta.xz --output-all=tmp/residues/sparse
./dev/docker/run just r treetime ancestral --method-anc=marginal --representation=dense --tree=data/sc2/2844/tree.nwk --alignment=data/sc2/2844/aln.fasta.xz --output-all=tmp/residues/dense
```

Compare `ancestral.sequences.fasta` of the two runs position by position.

## Related issues

The sparse backend is the default for marginal reconstruction ([N-representation-infer-dense-stub.md](N-representation-infer-dense-stub.md)), and the dense backend is its independent oracle.

- [H-timetree-sparse-dense-node-times-differ.md](H-timetree-sparse-dense-node-times-differ.md)
- [kb/decisions/ancestral-marginal-sparse-parsimony-chain.md](../decisions/ancestral-marginal-sparse-parsimony-chain.md): names this issue as the tracker of the remaining residue differences on `data/sc2/5100`
