# JTT92 frequencies and rates belong to other amino acids

## v0 location

`JTT92()` [packages/legacy/treetime/treetime/aa_models.py#L5-L65](../../packages/legacy/treetime/treetime/aa_models.py#L5-L65)

## Erratum

`JTT92()` stores the JTT equilibrium frequencies and rate matrix in the PAML residue order `ARNDCQEGHILKMFPSTWYV`. It passes those arrays by position to a GTR on `aa_nogap`, whose canonical states are in alphabetical order `ACDEFGHIKLMNPQRSTVWY`.

Only three residues share the same index in both orders: `A` (0), `S` (15), and `T` (16). The other 17 residues receive the equilibrium frequency and row and column rates of another amino acid:

| Index | `aa_nogap` residue | Assigned PAML residue | Assigned frequency | True frequency |
| --- | --- | --- | --- | --- |
| 1 | `C` | `R` | 0.05169 | 0.01980 |
| 4 | `F` | `C` | 0.01980 | 0.04013 |
| 10 | `M` | `L` | 0.09190 | 0.02383 |
| 17 | `V` | `W` | 0.01426 | 0.06600 |

Detailed balance and column-sum stoichiometry remain intact under any state permutation, so internal checks do not catch the mismatch.

## Evidence

### Contradicts published model and independent implementations

Every published and independent JTT source indexes the table in PAML residue order `ARNDCQEGHILKMFPSTWYV`:

| Source | Location | Residue order |
| --- | --- | --- |
| Jones, Taylor, and Thornton (1992) | Tables I-IV | `ARNDCQEGHILKMFPSTWYV` |
| PAML v4.10.10 | `dat/jones.dat`, `src/tools.c#L19` | `ARNDCQEGHILKMFPSTWYV` |
| IQ-TREE 3 | `model/modelprotein.cpp#L106-L127`, `alignment/alignment.cpp#L34` | `ARNDCQEGHILKMFPSTWYV` |
| PhyML | `src/init.c#L3114-L3559`, `src/utilities.c#L13871` | `ARNDCQEGHILKMFPSTWYV` |
| libpll-2 | `src/maps.c#L66-L81`, `#L334-L355`, `#L1488-L1494` | `ARNDCQEGHILKMFPSTWYV` |

In v0, the hardcoded frequencies match PAML order (`0.05169` for `R` second and `0.01980` for `C` fifth, as shown in the table above):

- Frequencies in PAML order: [packages/legacy/treetime/treetime/aa_models.py#L10-L31](../../packages/legacy/treetime/treetime/aa_models.py#L10-L31)
- Unpermuted assignment to `aa_nogap`: [packages/legacy/treetime/treetime/aa_models.py#L63-L64](../../packages/legacy/treetime/treetime/aa_models.py#L63-L64)
- Alphabetical `aa_nogap` definition: [packages/legacy/treetime/treetime/seq_utils.py#L23](../../packages/legacy/treetime/treetime/seq_utils.py#L23)

### Adjacent models align to alphabet order

All nucleotide models in v0 map their frequencies and matrix entries to the index order of `alphabets['nuc_nogap']`:

- `T92` frequency alignment: [packages/legacy/treetime/treetime/nuc_models.py#L184-L188](../../packages/legacy/treetime/treetime/nuc_models.py#L184-L188)
- Shared transition/transversion matrix helper: [packages/legacy/treetime/treetime/nuc_models.py#L243-L249](../../packages/legacy/treetime/treetime/nuc_models.py#L243-L249)

### Author defect marker

- Explicit marker `# attempt matrix (FIXME)`: [packages/legacy/treetime/treetime/aa_models.py#L35](../../packages/legacy/treetime/treetime/aa_models.py#L35)

## v0 impact

Every v0 run with `JTT92` uses a permuted amino-acid model. Seventeen of 20 equilibrium frequencies (including the equilibrium fill at sites without data, which selects `M` in place of `L`) and 187 of 190 unordered residue pairs receive wrong parameters.

## v1 status

`fn jtt92()` in [packages/treetime/src/gtr/get_gtr.rs](../../packages/treetime/src/gtr/get_gtr.rs) stores the residue order (`JTT92_RESIDUES`) beside the table and places each equilibrium frequency and exchangeability at `alphabet.index()` for its residue label.

## References

- Jones, David T., William R. Taylor, and Janet M. Thornton. 1992. "The Rapid Generation of Mutation Data Matrices from Protein Sequences." _Computer Applications in the Biosciences_ 8(3):275-282. https://doi.org/10.1093/bioinformatics/8.3.275
- PAML v4.10.10 `dat/jones.dat`: https://github.com/abacus-gene/paml/blob/4c7902fe972737ef5e80bb18f159a6e6acace3d3/dat/jones.dat#L1-L35
- IQ-TREE 3 JTT table: https://github.com/iqtree/iqtree3/blob/6100a5f08984fc48224a1209f9702cc19f46303f/model/modelprotein.cpp#L106-L127
- PhyML `Init_Qmat_JTT`: https://github.com/stephaneguindon/phyml/blob/42bb4b52f479938a3427dfe4357b861f0e306686/src/init.c#L3114-L3559
