# CMAPLE rejects an alignment with a run of missing data longer than 32,767 sites

`treetime build --tree-builder cmaple`, and `--build-tree` with `cmaple`, stop with exit status 1 when one sequence of the alignment holds a run of `N` or gaps longer than 32,767 sites. The message is the one of CMAPLE: "CMAPLE rejected the alignment: The sequence is longer than the maximum supported by the current build. Recompile CMAPLE with a larger `LengthType` to handle longer sequences (will increase memory use)."

## Cause

CMAPLE stores a run of `N` or gaps as one mutation with a length of type `LengthType`, which `utils/tools.h#L195` of CMAPLE `6942674` defines as `int16_t`. The constructor of `Mutation` (`alignment/mutation.cpp#L33-L38`) throws when a length exceeds the maximum of that type, 32,767. The archives of `binarylandia/build_phylo` build CMAPLE with this default. The message names the sequence length, but the limit applies to one run of missing data: a genome of any length passes as long as no run of `N` or gaps exceeds 32,767 sites.

## Evidence

- `data/mpox/clade-ii/500` (463 genomes of 197,209 sites): 2 sequences have a run of `N` or gaps longer than 32,767 sites, and the build stops with the message above (release build of the CLI, 8 threads)
- `data/mpox/clade-ii/1000` stops the same way, and `data/mpox/clade-ii/2000` (6 such sequences) stopped with exit status 1 in the dating calibration of [kb/decisions/tree-building-methods.md](../decisions/tree-building-methods.md)
- `data/sc2/2844` (29,903 sites) has no such run

## Fix direction

- Build CMAPLE in `binarylandia/build_phylo` with a 32-bit `LengthType`. The type costs nothing measurable: the standalone CMAPLE 2.0.0 at `6942674`, built once with `int16_t` and once with `int32_t`, matches to within 0.1 MB of peak memory and within run-to-run noise in time on 500, 1,000, and 2,000 SARS-CoV-2 genomes, and the `int32_t` build accepts the mpox alignments that the `int16_t` build rejects (up to 13,112 genomes of 197,209 sites, 2.6 GB of peak memory). The linked library was not measured
- Until then, let the error of TreeTime name the sequence and the run that exceeds the limit, because the message of CMAPLE points at the sequence length

## Impact

CMAPLE, the method designed for large sets of closely related genomes, fails on partial genomes of long viruses such as mpox, where a missing region can exceed 32,767 sites.
