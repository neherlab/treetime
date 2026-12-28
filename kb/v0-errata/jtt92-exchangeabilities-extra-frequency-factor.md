# JTT92 exchangeabilities carry an extra frequency factor

## v0 location

`JTT92()` [packages/legacy/treetime/treetime/aa_models.py#L60-L64](../../packages/legacy/treetime/treetime/aa_models.py#L60-L64)

## Erratum

The hardcoded matrix `Q` in `JTT92()` is already a unit-normalized rate generator with column sums zero (`max |col sum| = 3e-6`, `-\sum_i \pi_i Q_{ii} = 0.9999993`). Its off-diagonal entries satisfy `Q[i, j] = c \pi_i S_{ij}`, where `S` is the symmetric PAML `dat/jones.dat` exchangeability matrix and `c = 1 / (\pi^T S \pi) = 0.0099361` (matching all 380 off-diagonal entries within 0.04% relative and `1.02e-6` absolute, 6-decimal rounding).

`JTT92()` transforms `Q` with `W = Q * np.sqrt(pis[None, :] / pis[:, None])`, producing `W_{ij} = c S_{ij} \sqrt{\pi_i \pi_j}` (the off-diagonal symmetrized generator) instead of the exchangeabilities `Q_{ij} / \pi_i = c S_{ij}`. Because `GTR` multiplies `W` by `\pi` again, every residue pair receives an extra `\sqrt{\pi_i \pi_j}` factor that damps exchanges between rare residues.

For example, the ratio of A-R to A-N exchangeabilities is `58 / 54 = 1.0741` in the published table and `1.1825` after conversion. Across all 190 pairs, `\sqrt{\pi_i \pi_j}` spans `0.016805` (W-C) to `0.083985` (L-A), a `5.00x` relative distortion that no overall rate rescaling removes.

## Evidence

### Contradicts published model and independent implementations

Independent implementations form the generator by multiplying symmetric exchangeabilities `S_{ij}` once by `\pi`:

| Implementation | Exchangeability table | Rate-matrix assembly |
| --- | --- | --- |
| PAML v4.10.10 | `dat/jones.dat#L2-L32` | `src/codeml.c#L3414-L3444` |
| IQ-TREE 3 | `model/modelprotein.cpp#L106-L126` | `model/modelmarkov.cpp#L1478-L1520` |
| PhyML | `src/init.c#L3343-L3559` | `src/models.c#L449-L481` |

In v0, `Q` already satisfies detailed balance (`max |Q_{ij}\pi_j - Q_{ji}\pi_i| = 7.22e-8`) and `Q_{ij} / \pi_i = c S_{ij}`:

- Hardcoded generator `Q`: [packages/legacy/treetime/treetime/aa_models.py#L36-L57](../../packages/legacy/treetime/treetime/aa_models.py#L36-L57)
- Faulty conversion `W = Q * Spis`: [packages/legacy/treetime/treetime/aa_models.py#L60-L61](../../packages/legacy/treetime/treetime/aa_models.py#L60-L61)

### Internal contradiction with `GTR` and adjacent models

`GTR` expects frequency-free exchangeabilities `W` and multiplies by `\pi` itself. Passing `W = Q * sqrt(pi_j / pi_i)` makes `GTR.standard('JTT92').Q` disagree with the hardcoded `Q` in `aa_models.py` by factors of `0.2946x` to `1.4725x` off the diagonal, even ignoring the residue-order permutation. It also shrinks `JTT92(mu=1.0).mu` to `0.057035` inside `assign_rates()` before `GTR.standard()` resets `mu`.

- `GTR.Q` multiplies `W` by `Pi`: [packages/legacy/treetime/treetime/gtr.py#L130-L139](../../packages/legacy/treetime/treetime/gtr.py#L130-L139)
- `_eig_single_site()` multiplies `W` by `outer(sqrt(pi), sqrt(pi))`: [packages/legacy/treetime/treetime/gtr.py#L622-L624](../../packages/legacy/treetime/treetime/gtr.py#L622-L624)
- `assign_rates()` folds `average_rate` into `_mu`: [packages/legacy/treetime/treetime/gtr.py#L279-L281](../../packages/legacy/treetime/treetime/gtr.py#L279-L281)
- `GTR.standard()` overwrites `model.mu`: [packages/legacy/treetime/treetime/gtr.py#L460](../../packages/legacy/treetime/treetime/gtr.py#L460)
- Adjacent nucleotide models pass frequency-free `W`: [packages/legacy/treetime/treetime/nuc_models.py#L113-L240](../../packages/legacy/treetime/treetime/nuc_models.py#L113-L240)

### Author defect marker

- Explicit marker `# attempt matrix (FIXME)`: [packages/legacy/treetime/treetime/aa_models.py#L35](../../packages/legacy/treetime/treetime/aa_models.py#L35)

## v0 impact

Every v0 run with `JTT92` uses relative substitution rates distorted by `\sqrt{\pi_i \pi_j}`, independent of the residue-order permutation in [jtt92-residue-order.md](jtt92-residue-order.md).

## v1 status

`fn jtt92()` in [packages/treetime/src/gtr/get_gtr.rs](../../packages/treetime/src/gtr/get_gtr.rs) passes the 190 symmetric integer exchangeabilities (`JTT92_EXCHANGEABILITIES`) of PAML `dat/jones.dat` and the normalized equilibrium frequencies (`JTT92_PI`) of IQ-TREE 3 `model/modelprotein.cpp` (derived from PAML `dat/jones.dat`, whose 6-decimal values sum to `1.000001`) directly to `GTR::builder()`.

## References

- Jones, David T., William R. Taylor, and Janet M. Thornton. 1992. "The Rapid Generation of Mutation Data Matrices from Protein Sequences." _Computer Applications in the Biosciences_ 8(3):275-282. https://doi.org/10.1093/bioinformatics/8.3.275
- PAML v4.10.10 `dat/jones.dat`: https://github.com/abacus-gene/paml/blob/4c7902fe972737ef5e80bb18f159a6e6acace3d3/dat/jones.dat#L1-L35
- IQ-TREE 3 JTT table: https://github.com/iqtree/iqtree3/blob/6100a5f08984fc48224a1209f9702cc19f46303f/model/modelprotein.cpp#L106-L127
- PhyML `Init_Qmat_JTT`: https://github.com/stephaneguindon/phyml/blob/42bb4b52f479938a3427dfe4357b861f0e306686/src/init.c#L3114-L3559
