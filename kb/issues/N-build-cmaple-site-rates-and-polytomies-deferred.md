# `cmaple` offers neither site rates nor multifurcating trees

CMAPLE 2.0.0 can model rate variation among sites (`--site-rate NONE|SCALAR|MATRIX`) and can write a multifurcating tree (`--out-mul-tree`). The CMAPLE shim of `binarylandia/build_phylo` accepts neither, so `CmapleParams` has no field for them. Both need new CMAPLE archives, and the CMAPLE archives of the published release `phylo-1-2026-12-10_16-59-31` cannot change, so the work waits for the next new release of `build_phylo`.

## Value

Probes of the CMAPLE 2.0.0 program (GTR, seed 1, one run per cell, on the build host), scored on the fixed topology with RAxML-NG `GTR+G`:

| Dataset             | `NONE`                | `SCALAR`           | `MATRIX`           |
| ------------------- | --------------------- | ------------------ | ------------------ |
| `data/zika/86`      | -20645.75 (below 1 s) | -20645.75          | -20647.40          |
| `data/flu/h3n2/500` | -12753.38 (about 1 s) | -12752.29          | -12756.34          |
| `data/rsv/a/2000`   | -336056.41 (203 s)    | -335634.48 (413 s) | -335100.93 (366 s) |

`MATRIX` raises the score of the `data/rsv/a/2000` tree by 955 log-likelihood units; on the other datasets the largest gain is 1.1. The RSV tree of `cmaple` also gives a low clock rate ([M-build-cmaple-rsv-tree-gives-low-clock-rate.md](M-build-cmaple-rsv-tree-gives-low-clock-rate.md)); whether site rates change that is not measured.

Search modes of the same program (4 threads), for comparison:

| Dataset             | `NORMAL`           | `FAST`            | `NORMAL` with shallow search | `EXHAUSTIVE`       |
| ------------------- | ------------------ | ----------------- | ---------------------------- | ------------------ |
| `data/flu/h3n2/500` | -12753.38          | -12763.03         | -12753.38                    | -12753.38          |
| `data/rsv/a/2000`   | -336058.73 (192 s) | -345218.46 (65 s) | -336304.49 (193 s)           | -336058.73 (209 s) |

## Design for the next release

Line numbers refer to CMAPLE `6942674`, the source of the archives.

- **`site_rates`** (`none`, `scalar`, `matrix`): the program's `--site-rate` sets both fields `Params::rate_variation` and `Params::site_specific_rate_matrix` only for `NONE`; `SCALAR` and `MATRIX` each set one field and leave the other as it was (`utils/tools.cpp#L1443-L1461`); the program fails when both are set (`#L1577-L1579`). The archive shim builds the model without them (`shim/cmaple/tt_cmaple.cpp#L161` of `build_phylo`). The new shim sets both fields explicitly for each value and passes them to the `Model` constructor, as the program does (`maple/cmaple.cpp#L127-L131`)
- **`polytomies`** (bool): `--out-mul-tree` selects `Tree::MUL_TREE` (`utils/tools.cpp#L1238-L1241`, `tree/tree.h#L31-L35`) for the export of the result (`shim/cmaple/tt_cmaple.cpp#L169-L176`)
- **No files**: `ModelDNARateVariation` writes `<prefix>.rateMatrices.txt` and `<prefix>.countMatrices.txt` when the verbose mode is above `VB_MIN` (`model/model_dna_rate_variation.cpp#L139-L144`, `#L640-L644`). The archive must write no file, so a patch removes these writes or the shim lowers the verbose mode, which it sets to `VB_MED` (`shim/cmaple/tt_cmaple.cpp#L67`), to `VB_MIN`
- **Progress and cancel**: `ModelDNARateVariation::estimateRates()` (`model/model_dna_rate_variation.cpp#L95-L159`) runs one pass over the whole tree for `SCALAR` and up to `rate_variation_max_num_EM_steps` (default 20, `utils/tools.cpp#L632`) EM rounds for `MATRIX`, without a progress report or a cancel point. A patch adds both, with RAII buffers, so a cancel frees the memory of the round. TreeTime passes no cancel callback (it stops a web run by ending its worker), so only the progress report matters to TreeTime
- **TreeTime**: add the fields to `CmapleParams`, the schema, and the settings form, with the time cost of `scalar` and `matrix` in the doc comments (1.8x to 2x the time of `none` on `data/rsv/a/2000`)
