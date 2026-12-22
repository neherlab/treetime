# Sparse and dense log-likelihoods differ on alignments without gaps or `N`

In the measurements below, the sparse marginal log-likelihood was lower than the dense one on the same tree with the same branch lengths even after removing every column with a gap or `N`.

| Dataset | Alignment | Sparse minus dense |
|---|---|---|
| `rsv/a/20` | original | -0.62 |
| `rsv/a/20` | columns with gaps or `N` removed | -0.45 |
| `dengue/20` | original | -0.13 |
| `dengue/20` | columns with gaps or `N` removed | -0.12 |
| `lassa/L/20`, `ebola/20` | columns with gaps or `N` removed | 0 |
| `sc2/2844` | original, final `optimize` tree | -5.0 |

The differences moved `optimize` tip lengths by up to 1.3% between the two representations on `dengue/20` and left node dates of `rsv/a/20` and `lassa/L/20` slightly apart. `rsv/a/20` and `dengue/20` still contain IUPAC ambiguity codes after the column filter.

> [!WARNING]
> **Needs review.** Both passes now fold a site only if it meets both the relative and absolute limits for the shared profile ([kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md)), and those limits apply to each fold, not to the total log-likelihood. Repeat the measurements; the IUPAC lead below remains if a larger difference stays.

> [!IMPORTANT]
> **Investigation required.** Two causes fit the data: the folding approximation ([kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md)), and the handling of IUPAC codes in sparse messages. Compare sparse and dense per site on `rsv/a/20` after the column filter, once with the folding threshold disabled and once with the IUPAC codes replaced by `N`, to tell them apart.

## Related issues

- [kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md): below the root, the threshold fold also folded substitution sites; on `data/rsv/a/20`, the exact bitwise rule moved the `optimize` branch lengths by at most 3.9e-7, while sparse and dense still differ by up to 2.0e-5, so that change alone did not explain the residual there
