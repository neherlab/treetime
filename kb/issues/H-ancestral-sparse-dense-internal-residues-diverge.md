# Sparse and dense marginal reconstruction disagree on some internal-node residues

> [!WARNING]
> **Needs review.** These comparisons predate the [resolved history](../reports/sparse-resolved-history.md) and the use of inferred letters for indel output. Repeat both comparisons on the current revision. At each differing internal site first check for residue evidence below the node. Where none exists, sparse reconstruction inherits the resolved parent letter even if propagation alone would change the marginal mode. Compare profiles separately from emitted letters there. At sites with data, trace any unexplained differences as described below.

## Symptom

For the same tree and alignment, the sparse and dense marginal backends reconstruct different residues at a few positions of internal nodes. On the example datasets, every known difference lies at a position or in a stretch where many leaves carry gaps or unknown characters, but gaps and unknown characters are not necessary: the two-leaf reproduction below has neither.

`ancestral --method-anc=marginal` with each `--representation`, release build of commit `d5c930c2c`, `ancestral.sequences.fasta` of the two runs compared position by position over the internal nodes:

| Dataset                                 | Internal nodes | Nodes that differ | Positions that differ |
| --------------------------------------- | -------------- | ----------------- | --------------------- |
| `data/rsv/a/20`, default model and JC69 | 18             | 0                 | 0                     |
| `data/dengue/100`                       | 98             | 0                 | 0                     |
| `data/sc2/2844`                         | 1951           | 54                | 2                     |

On `data/sc2/2844`, 0-based position 43 is `T` in sparse and `C` in dense on 40 nodes (for example `NODE_0000969` to `NODE_0000973`), and position 21986 is `A` in sparse and `G` in dense on 14 nodes. Both backends place every gap and unknown character at the same positions ([kb/decisions/ancestral-dense-gap-rule-observed-leaf-gaps.md](../decisions/ancestral-dense-gap-rule-observed-leaf-gaps.md)), so the differences are canonical states only. With `--ambiguity-threshold=0.2` ([kb/decisions/ambiguity-report-of-plausible-states.md](../decisions/ambiguity-report-of-plausible-states.md)), both backends write the same 328 ambiguity codes on `data/dengue/100`.

The sparse backend also writes indel content that differs from dense (`homoplasy` on `data/rsv/a/20`). That difference has a separate cause, the Fitch states as the source of the indel content: [M-ancestral-sparse-indel-content-from-fitch-states.md](M-ancestral-sparse-indel-content-from-fitch-states.md).

## Root cause before the profile comparison changed

The sparse forward pass replaces the posterior of a non-root node by the shared profile of the node's Fitch state, also when the posterior peaks at another state. The marginal sequence then keeps the Fitch state at that position.

- `fn combine_messages()` drops the explicit posterior of a site when the largest probability of **any** state exceeds $1 - \epsilon$ and the labels of all messages equal the site label (`all_states_equal`) [packages/treetime/src/partition/marginal/sparse/message.rs#L104-L105](../../packages/treetime/src/partition/marginal/sparse/message.rs#L104-L105). Only the other branch of the condition, `fn is_shared_profile()`, checks that the most likely state is the label state. The forward pass calls it with $\epsilon$ = `POSTERIOR_FOLD_EPS` = 1e-4
- Below the root, `fn SparseForwardPass::edge()` builds the posterior from two messages only, the message from the parent and the node's own message to its parent [packages/treetime/src/partition/marginal/sparse/forward.rs#L180-L188](../../packages/treetime/src/partition/marginal/sparse/forward.rs#L180-L188). Both carry the node's label, the state of its Fitch sequence (`fn own_state()`), so their labels agree also when a child disagrees ([M-sparse-non-root-posterior-folds-sites-where-a-child-disagrees.md](M-sparse-non-root-posterior-folds-sites-where-a-child-disagrees.md))
- A dropped site reads the shared profile of the label state. The reconstructed sequence starts from the Fitch sequence and overwrites only explicit sites [packages/treetime/src/partition/marginal/sparse/reconstruct.rs#L59-L66](../../packages/treetime/src/partition/marginal/sparse/reconstruct.rs#L59-L66), so a posterior with peak `G` at a node whose Fitch state is `A` gives `A`

The backward pass folds only above $1 - 10^{-15}$ (`LIKELIHOOD_FOLD_EPS`), so the forward threshold does not control the backward pass.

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

`test_prop_marginal_dense_sparse_simulated_agree_on_states` [`packages/treetime/src/ancestral/__tests__/test_prop_marginal_dense_sparse_simulated.rs`](../../packages/treetime/src/ancestral/__tests__/test_prop_marginal_dense_sparse_simulated.rs) reconstructs data from the simulation generator (`arb_simulated_case()`: coalescent trees of 6 to 20 tips, a random GTR, 300 to 1500 sites, no gaps or unknown characters) and asserts that the most likely state of every internal node is the same in both backends at every site where the two largest dense posterior probabilities differ by more than `1e-3`. With the backward pass folding only above 1 - 1e-15, the test passed 24 seeds of 64 cases each and the two cases of its regression file; with the fold at 1 - 1e-4 it failed. It passes with the relative fold of [kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md) and runs in every test run with a fixed seed.

## Impact and scope

The sparse backend is the default. Dense and sparse are independent representations of the same model; in the cases above, sparse with the forward fold disabled gives the dense posterior, and sparse with the fold writes the Fitch state instead of the most likely state of that posterior. Downstream consumers see different internal sequences and mutations depending on `--representation`. The affected positions are those where the posterior of a non-root node exceeds $1 - 10^{-4}$ in a state other than its Fitch state.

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

- The forward pass folded a variable position into the shared profile of its state when its posterior peak exceeded 1 - 1e-4. The relative fold of [kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md) replaced this rule; the residues have not been compared again since
- The sparse messages of gapped data (the node identity now holds on gapped data): position 43 of `data/sc2/2844` lies in the 5' region where many leaves carry unknown characters

## Check the remaining differences

Repeat the comparisons with the [relative profile comparison](../decisions/sparse-fold-relative-tolerance.md) and the [resolved history](../reports/sparse-resolved-history.md). The results above describe the threshold rule.

## Related issues

The sparse backend is the default of every run ([N-representation-infer-dense-stub.md](N-representation-infer-dense-stub.md)), and the dense backend is its independent oracle.

- [H-timetree-sparse-dense-node-times-differ.md](H-timetree-sparse-dense-node-times-differ.md)
- [kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md): below the root, the threshold fold folded sites where a child disagrees with the node; the exact bitwise rule left the internal residues of `ancestral --method-anc=marginal --representation=sparse` on `data/rsv/a/20` and `data/mpox/clade-ii/500` unchanged
