# CMAPLE rejects an alignment with a run of missing data longer than 32,767 sites

`treetime build --tree-builder cmaple`, and `--build-tree` with `cmaple`, stop with exit status 1 when one sequence of the alignment holds a run of `N` or gaps longer than 32,767 sites. The message is the one of CMAPLE: "CMAPLE rejected the alignment: The sequence is longer than the maximum supported by the current build. Recompile CMAPLE with a larger `LengthType` to handle longer sequences (will increase memory use)."

## Cause

CMAPLE stores a run of `N` or gaps as one mutation with a length of type `LengthType`, which `utils/tools.h` defines as `int16_t`. The constructor of `Mutation` (`alignment/mutation.cpp`) throws when a length exceeds the maximum of that type, 32,767. The archives of `binarylandia/build_phylo` build CMAPLE with this default. The message names the sequence length, but the limit applies to one run of missing data: a genome of any length passes as long as no run of `N` or gaps exceeds 32,767 sites.

## Evidence

- `data/mpox/clade-ii/500` (463 genomes of 197,209 sites): 2 sequences have a run of `N` or gaps longer than 32,767 sites, and the build stops with the message above (release build of the CLI, 8 threads)
- `data/mpox/clade-ii/1000` stops the same way, and `data/mpox/clade-ii/2000` (6 such sequences) stopped with exit status 1 in the dating calibration of [kb/decisions/tree-building-methods.md](../decisions/tree-building-methods.md)
- `data/sc2/2844` (29,903 sites) has no such run

## Fix direction

- Build CMAPLE in `binarylandia/build_phylo` with a 32-bit `LengthType`, and measure the memory of a build of `sc2/5100` and of `mpox/clade-ii/2000` before and after, because CMAPLE warns that a larger type increases memory use
- Until then, the error of TreeTime names the sequence and the run that exceed the limit, because the message of CMAPLE points at the sequence length

## Impact

CMAPLE, the method designed for large sets of closely related genomes, fails on partial genomes of long viruses such as mpox, where a missing region can exceed 32,767 sites.

## The memory cost of a wider `LengthType` is nil

The measurement this issue asks for is done, on the standalone binary rather than the linked library ([kb/reports/2026-12-19-large-scale-tree-building-benchmark.md](../reports/2026-12-19-large-scale-tree-building-benchmark.md)). CMAPLE 2.0.0 at `6942674`, built once with the stock `int16_t` and once with `int32_t`, matches to within 0.1 MB of peak RSS and within run-to-run noise in time on 500, 1,000 and 2,000 SARS-CoV-2 genomes, and the `int32_t` build accepts the mpox alignments (up to 13,112 genomes of 197,209 sites, 2.6 GB) that the stock build rejects. The warning of CMAPLE about memory does not show up at these sizes, so `binarylandia/build_phylo` can widen the type without a tradeoff to weigh.
