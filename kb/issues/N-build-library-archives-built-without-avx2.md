# Compile-time SIMD library archives are built for x86-64-v2 without AVX2

The x86_64 images of `binarylandia/build_phylo` compile baseline code with `-march=x86-64-v2` (`TARGET_CPU_FLAGS` in `dev/x86_64-unknown-linux-gnu.dockerfile`). Two libraries, IQ-TREE and RAxML-NG, compile additional AVX, AVX2, and FMA kernel libraries with their own flags and select them by CPU features at run time (`LIBRARY_KERNEL_FILES` and `LIBRARY_KERNEL_LIBS` in `scripts/main` of `build_phylo` at `5a502a0` [[src](https://github.com/binarylandia/build_phylo/blob/5a502a0f060488476d9a89edcc8fbf8cdc86716a/scripts/main#L149-L166)]). Four other libraries choose their vector kernels when they are compiled, so the baseline flag fixes their shipped x86_64 archives at SSE3 without AVX2/FMA or run-time dispatch:

- **FastTree 2.2**: builds in double precision (`USE_DOUBLE`), and its source notes that double precision relies on AVX2 to avoid a slowdown
- **CMAPLE**: built without its own `-mavx` flags
- **RAxML 8**: one binary per instruction set, `Makefile.SSE3.PTHREADS.gcc` with `-msse3` and `Makefile.AVX2.PTHREADS.gcc` with `-mavx2 -D_FMA -march=core-avx2` for the likelihood file [[src](https://github.com/stamatak/standard-RAxML/blob/36ec36110631c34692abcd4f24ca7b3e2fea742a/Makefile.AVX2.PTHREADS.gcc?plain=1#L22-L23)]; the shipped archive carries the SSE3 variant on x86_64 (and SSE3 via `sse2neon.h` on aarch64, generic C on WebAssembly, `scripts/main` [[src](https://github.com/binarylandia/build_phylo/blob/5a502a0f060488476d9a89edcc8fbf8cdc86716a/scripts/main#L856-L861)])
- **VeryFastTree**: `-ext AUTO` (the default [[src](https://github.com/citiususc/veryfasttree/blob/518a3b57f46f84671a515587434d88011512e4a3/main.cpp#L480-L482)]) reads the preprocessor macros `__SSE2__` and `__AVX__`, not the CPU [[src](https://github.com/citiususc/veryfasttree/blob/518a3b57f46f84671a515587434d88011512e4a3/src/VeryFastTree.cpp#L47-L57)]. It picks `AVX2` only in double precision with `__AVX__` defined, and for nucleotides it lowers single precision from `AVX2` to `SSE3` [[src](https://github.com/citiususc/veryfasttree/blob/518a3b57f46f84671a515587434d88011512e4a3/src/VeryFastTree.cpp#L59-L66)]. The AVX kernels exist only in a build that defines `__AVX__` [[src](https://github.com/citiususc/veryfasttree/blob/518a3b57f46f84671a515587434d88011512e4a3/src/VeryFastTree.cpp#L288-L295)], so an x86-64-v2 archive runs SSE3 kernels, and a build with `-mavx2` has no check that the CPU supports them

RAxML-NG (2.0.4) needs no second build: its coraxlib library compiles the AVX and AVX2 kernels with their own flags [[src](https://github.com/Exelixis-Lab/coraxlib/blob/a2c8c6984438ed1e7aadd354f8396a1ddbdc3b69/cmake/simd.cmake#L3-L4)] and guards each kernel with a CPU feature test at run time (`CORAX_HAS_CPU_FEATURE`, for example [[src](https://github.com/Exelixis-Lab/coraxlib/blob/a2c8c6984438ed1e7aadd354f8396a1ddbdc3b69/src/corax/core/partition.c#L442)]). The shipped x86_64 archive build explicitly keeps and verifies these kernels: `scripts/main` whitelists `coraxlib`'s `/kernel/avx2?/[^/]+\.c$` files, asserts that `libcorax_avx.a` and `libcorax_avx2.a` are built on all non-WebAssembly `x86_64-*` targets, and links them into `libtt_raxmlng*.a` [[src](https://github.com/binarylandia/build_phylo/blob/5a502a0f060488476d9a89edcc8fbf8cdc86716a/scripts/main#L154-L166)] [[src](https://github.com/binarylandia/build_phylo/blob/5a502a0f060488476d9a89edcc8fbf8cdc86716a/scripts/main#L839-L853)] (with `patches/raxmlng/0016-avx2-needs-fma.patch` requiring both AVX2 and FMA CPUID bits before selecting the AVX2 kernels).

## Measured gain

The only measurement is for RAxML 8 (`36ec361`, `-f d -m GTRCAT -c 25 -p 235813`) on `data/flu/h3n2/500`, from upstream program builds, not the archive, one seed per cell, on a build host:

| Build           | Threads | Time | Score        |
| --------------- | ------- | ---- | ------------ |
| SSE3            | 1       | 63 s | -12752.76    |
| AVX2            | 1       | 49 s | -12752.77    |
| SSE3 (pthreads) | 4       | 22 s | -12752.76    |
| AVX2 (pthreads) | 4       | 17 s | not recorded |

The AVX2 build is 1.29 times faster than the SSE3 build with 1 and with 4 threads. Under the same IQ-TREE scoring, the AVX2 tree scores -12752.77 against -12752.76, so the two kernels returned different trees and the kernel is part of what makes a run repeat. On `data/zika/86` the AVX2 build takes 5 s with 1 thread against 7 s. No other library is measured.

## Deferred

- **No `kernel` field**: the TreeTime options of RAxML 8, VeryFastTree, and RAxML-NG offer no field to choose the kernel. RAxML 8 and VeryFastTree have one kernel in the archive, and RAxML-NG selects the best kernel that the CPU has
- **No run-time dispatch**: the archives hold one variant per library, so an x86_64 machine with AVX2 runs the SSE3 kernels of the four libraries above

## RAxML-NG `--force` skips the CPU check for every kernel

`--simd avx2` on a CPU without AVX2 stops with the message "Cannot detect AVX2 instruction set on your system" [[src](https://github.com/amkozlov/raxml-ng/blob/c6e3e1f42597d9b167de1d887050df2994c9207b/src/CommandLineParser.cpp#L263-L273)]. When `force_mode` is set, the same check calls `corax_hardware_ignore()` instead. That function sets every feature flag of coraxlib to present, including `avx2_present`, and `altivec_present` on x86 [[src](https://github.com/Exelixis-Lab/coraxlib/blob/a2c8c6984438ed1e7aadd354f8396a1ddbdc3b69/src/corax/util/hardware.c#L174-L188)]. The run-time guards of the kernels read these flags, so after the call each guard accepts every kernel, and the kernel that `--simd` names runs on a CPU without it.

Every form of `--force` sets `force_mode`, also the form that names one safety check to disable, such as `--force msa_dups` [[src](https://github.com/amkozlov/raxml-ng/blob/c6e3e1f42597d9b167de1d887050df2994c9207b/src/CommandLineParser.cpp#L1015-L1031)]. A caller that disables one unrelated check therefore also loses the CPU check, whenever `--simd` names a kernel above the CPU.

The archive always passes `--force perf_threads` (`include/tt_raxmlng.h#L40` of `build_phylo`) and accepts no `--simd`, so it runs the best kernel that the CPU has. It must not pass `--simd` while it passes `--force`, and a future `kernel` field must test the CPU itself before it names a kernel.

> [!IMPORTANT]
> **Investigation required.** Time `treetime build --tree-builder fasttree` on `data/sc2/5100` and `data/dengue/2000` with today's archive and with an archive built for x86-64-v3, on one host. FastTree ran longer than 30 minutes on `sc2/5100` with 8 threads. Repeat for CMAPLE and VeryFastTree, and measure RAxML 8 from the archive build (the 1.29 times above comes from upstream builds). Run RAxML-NG with `--simd avx2 --force` on a CPU without AVX2 to confirm the illegal instruction that the source implies; no run has checked it.

## Fix direction

When the gain is real, build each library with a compile-time kernel twice per x86_64 archive (x86-64-v2 and x86-64-v3) and choose the variant at run time by the CPU features that TreeTime reads, because neither VeryFastTree nor the RAxML 8 binaries check the CPU. The choice becomes part of the build record, because the kernel changes the tree (RAxML 8) or the scores (reproducibility contract of [kb/decisions/tree-building-methods.md](../decisions/tree-building-methods.md)).
