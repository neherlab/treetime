# FastTree archives are built for x86-64-v2 without AVX2

The x86_64 images of `binarylandia/build_phylo` compile every library with `-march=x86-64-v2` (`TARGET_CPU_FLAGS` in `dev/x86_64-unknown-linux-gnu.dockerfile`), without AVX2 and FMA and without dispatch at run time. FastTree 2.2 builds in double precision (`USE_DOUBLE`), and its source notes that double precision relies on AVX2 to avoid a slowdown. CMAPLE is built without its own `-mavx` flags as well.

> [!IMPORTANT]
> **Investigation required.** Time `treetime build --tree-builder fasttree` on `data/sc2/5100` and `data/dengue/2000` with today's archive and with an archive built for x86-64-v3, on one host. FastTree ran longer than 30 minutes on `sc2/5100` with 8 threads.

## Fix direction

When the gain is real, build the libraries twice per x86_64 archive (x86-64-v2 and x86-64-v3) and choose the variant at run time by the CPU features.
