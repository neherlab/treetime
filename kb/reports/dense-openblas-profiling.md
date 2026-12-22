# Dense mode performance investigation

Date: 2026-04-30
Commit: `554f3ea8` (`docs(known-issues): update dense test regression to reflect fixed tests`)

## 1. Problem statement

The experiment measures how much CPU time a threaded OpenBLAS uses during dense ancestral reconstruction. The project archives use sequential OpenBLAS. A system build can still link a threaded library (section 5).

## 2. Setup

### 2.1 Dataset

All experiments used the same dataset and command at the report commit:

- Dataset: `flu/h3n2/500` (500 tips, ~1800 nt alignment)
- Command: `treetime ancestral --method-anc=marginal --dense=true --tree=data/flu/h3n2/500/tree.nwk --outdir=tmp/profile/ancestral data/flu/h3n2/500/aln.fasta.xz`

### 2.2 Build configuration

The experiments used the `profiling` profile for `perf` (999 Hz, DWARF call graphs) and `release` for `hyperfine` (one warm-up, five runs). The current recipes are `./dev/docker/run just build-profiling treetime` (alias `bp`) and `./dev/docker/run just build-release treetime`, and `just profile` (host, `dev/profile`) builds the profiling binary in the container and runs `perf` on the host; see [docs/en/development/performance.md](../../docs/en/development/performance.md). Binaries are generated artifacts and are absent from a clean checkout.

### 2.3 OpenBLAS source

At the report commit, the containers used prebuilt static OpenBLAS from [binarylandia/build_openblas](https://github.com/binarylandia/build_openblas). The [2024-11-07 release](https://github.com/binarylandia/build_openblas/releases/tag/2024-11-07_22-51-18) provides both variants for each target triplet:

- `openblas-static-threads-0.3.28` -- threaded (includes internal thread pool)
- `openblas-static-0.3.28` -- sequential (no thread pool)

### 2.4 Host kernel settings

`perf_event_paranoid = -1`, `kptr_restrict = 0` (required for full symbol resolution and kernel frame capture).

## 3. Experiments

### 3.1 Baseline profile (threaded OpenBLAS)

**Method.** Built the profiling binary linked against `openblas-static-threads-0.3.28` (the variant originally configured in the project). Collected a CPU profile with `perf record`, then extracted flat self-time with `perf report`. Separately, built a release binary and measured wall time with `hyperfine`.

**Profile results.** ~5000 samples across all threads. Self-time, flat:

| Self % | Symbol                            | Category            |
| -----: | --------------------------------- | ------------------- |
|  49.5% | `blas_thread_server`              | BLAS idle spin      |
|   5.0% | `crossbeam_deque::Stealer::steal` | rayon work-stealing |
|   4.2% | `__ieee754_log_fma`               | libm log            |
|   3.0% | `argmax_first`                    | treetime-utils      |
|   2.0% | `softmax_with_log_norm`           | treetime-utils      |
|   1.7% | `get_branch_mutation_matrix`      | GTR inference       |
|   1.4% | `accumulate_mutation_counts`      | GTR inference       |
|   1.2% | `normalize_inplace`               | marginal dense      |
|   1.1% | `Alphabet::seq2prof`              | sequence init       |
|   1.1% | `rayon wait_until_cold`           | rayon idle          |
|   0.9% | `__ieee754_exp_fma`               | libm exp            |
|   0.8% | `dgemm_kernel_HASWELL`            | BLAS matmul         |

**Wall time.**

| Metric   | Value         |
| -------- | ------------- |
| Wall     | 811 ms +/- 23 |
| User CPU | 2075 ms       |

### 3.2 Sequential OpenBLAS

**Method.** Selected `openblas-static-0.3.28` instead of `openblas-static-threads-0.3.28` (both from the same [binarylandia release](https://github.com/binarylandia/build_openblas/releases/tag/2024-11-07_22-51-18)). Rebuilt Docker image. Clean-rebuilt both profiling and release binaries. Verified `blas_thread_server` symbol is absent from the binary. Ran the profile and benchmark procedure from 3.1.

**Profile results.** ~4100 samples across all threads. Self-time, flat:

| Self % | Symbol                            | Category            |
| -----: | --------------------------------- | ------------------- |
|   9.8% | `crossbeam_deque::Stealer::steal` | rayon work-stealing |
|   8.7% | `__ieee754_log_fma`               | libm log            |
|   6.7% | `argmax_first`                    | treetime-utils      |
|   3.4% | `get_branch_mutation_matrix`      | GTR inference       |
|   2.9% | `softmax_with_log_norm`           | treetime-utils      |
|   2.7% | `normalize_inplace`               | marginal dense      |
|   2.6% | `accumulate_mutation_counts`      | GTR inference       |
|   2.3% | `rayon wait_until_cold`           | rayon idle          |
|   2.1% | `Alphabet::seq2prof`              | sequence init       |
|   1.8% | `ndarray Zip::map_collect_owned`  | ndarray             |
|   1.8% | `__ieee754_exp_fma`               | libm exp            |
|   1.7% | `dgemm_oncopy_HASWELL`            | BLAS pack           |
|   1.3% | `dgemm_kernel_HASWELL`            | BLAS matmul         |

**Wall time.**

| Metric   | Value         |
| -------- | ------------- |
| Wall     | 781 ms +/- 22 |
| User CPU | 868 ms        |

## 4. Conclusions

### 4.1 Threaded OpenBLAS was a configuration defect

The baseline profile (3.1) shows 49.5% of all CPU cycles spent in `blas_thread_server` -- the OpenBLAS internal thread pool busy-waiting for work. Actual BLAS compute (`dgemm_kernel_HASWELL`) accounts for 0.8%. The measured build used 5x5 matrices (nucleotide transition probability matrices). Threading overhead for matrices this small is pure waste.

Switching to sequential OpenBLAS (3.2) eliminates `blas_thread_server` entirely. Comparing the two runs:

| Metric    | Threaded (3.1) | Sequential (3.2) | Change            |
| --------- | -------------- | ---------------- | ----------------- |
| Wall time | 811 ms +/- 23  | 781 ms +/- 22    | 1.04x faster (4%) |
| User CPU  | 2075 ms        | 868 ms           | 2.4x less user CPU time |

Wall time improvement is modest because rayon already parallelizes real work across cores -- the BLAS threads were wasting cycles, not blocking the critical path. The CPU savings are the real win: 2.4x reduction in total user CPU, meaning less power, less thermal pressure, and less interference with other processes on the machine.

### 4.2 Where time goes after the fix

With the BLAS spin eliminated, the profile from 3.2 reveals where dense marginal reconstruction actually spends time. Filtering to application and library functions, normalized to 100% of useful work:

| Category                       | Share | Top functions                                                                            |
| ------------------------------ | ----: | ---------------------------------------------------------------------------------------- |
| Math primitives (log/exp/norm) | 36.2% | `log_fma`, `softmax_with_log_norm`, `normalize_inplace`, `exp_fma`, `normalize_from_log` |
| GTR inference                  | 13.0% | `get_branch_mutation_matrix`, `accumulate_mutation_counts`                               |
| Argmax / sequence extract      | 12.6% | `argmax_first`                                                                           |
| ndarray ops                    |  9.3% | `zip_mut_with`, `map_collect_owned`, `map`, `sum_axis`                                   |
| BLAS matmul                    |  6.5% | `dgemm_kernel`, `dgemm_oncopy`                                                           |
| Sequence init                  |  4.5% | `Alphabet::seq2prof`                                                                     |
| Map lookups / hashing          |  3.6% | `IndexMap::get`, `hash_one`                                                              |
| Other treetime                 |  3.3% | `assign_sequence`, `edge_subs`                                                           |

The dominant cost is log-space probability arithmetic in the marginal forward/backward passes: `log` and `exp` calls for normalization, softmax, and profile updates. This is intrinsic to the dense algorithm which processes every alignment column at every node.

### 4.3 Dense performance on this dataset is acceptable

781 ms wall time for 500 tips with full marginal reconstruction is not a bottleneck.

### 4.4 Remaining overhead is algorithmic

Log/exp arithmetic (36%), per-column GTR inference (13%), and per-column argmax (13%) are all O(L) in alignment length. The primary lever for further improvement is reducing L through column compression. Rayon work-stealing at 9.8% suggests task granularity could also be coarsened.

### 4.5 Vectorized state selection on dense edges

A separate experiment at `6396f86a` compared per-row and vectorized selection of the most likely parent and child states in `edge_subs()`. It measured the whole dense marginal `ancestral` command in a release build with sequential OpenBLAS (one warmup, five measured runs with `hyperfine`).

| Dataset | Scalar wall time | Vectorized wall time | User CPU time saved |
| --- | ---: | ---: | ---: |
| `flu/h3n2/500` | 775 ± 13 ms | 739 ± 5 ms | 44 ms |
| `mpox/clade-ii/20` | 4.36 ± 0.04 s | 4.23 ± 0.06 s | 142 ms |
| `mpox/clade-ii/100` | 23.0 ± 0.1 s | 22.4 ± 0.2 s | 712 ms |

These are historical timings. [Dense ancestral output](../../packages/treetime/src/partition/marginal/reconstruction.rs#L261-L275) compares emitted sequences. The [scalar profile loop](../../packages/treetime/src/partition/marginal/dense/partition.rs#L91-L122) still runs for branch counts. The old timings cannot predict the benefit of changing this loop in the optimizer. See [kb/issues/N-optimize-initial-guess-alloc.md](../issues/N-optimize-initial-guess-alloc.md).

## 5. Builds against a system OpenBLAS

The build script of `packages/treetime-openblas` probes `openblas` with pkg-config. It finds the single-threaded project archive of `.config/mise.toml` (hosts) or `.config/mise.image.toml` (containers), or, without those archives, the OpenBLAS of the system. Which variant a system build links depends on the installed package.

On Debian and Ubuntu the `libopenblas-dev` metapackage can select a threaded implementation. The install help of the build script and the dependency list of [docs/en/development/index.md](../../docs/en/development/index.md) name `libopenblas-dev`, and the section "Host" of [docs/en/development/setup.md](../../docs/en/development/setup.md) asks for `OPENBLAS_NUM_THREADS=1` in that case.

### 5.1 Checking the current setup

**Check which system OpenBLAS package is installed:**

```bash
dpkg -l | grep openblas
```

- `libopenblas-pthread-dev` -- threaded (affected by this issue)
- `libopenblas-serial-dev` -- sequential (not affected)
- `libopenblas-openmp-dev` -- OpenMP threaded (also affected)

**Check which OpenBLAS pkg-config finds:**

```bash
pkg-config --modversion --variable=libdir openblas
```

**Check the library used by the binary:**

```bash
treetime debug
```

Read `parallel_mode` and `num_threads` ([packages/treetime-utils/src/init/openblas.rs#L20-L41](../../packages/treetime-utils/src/init/openblas.rs#L20-L41)). A stripped binary or a dynamically linked library can hide `blas_thread_server` from `nm`.

### 5.2 Mitigation options

1. For a pthreads build, set `OPENBLAS_NUM_THREADS=1` in the shell before starting TreeTime
2. For a sequential system library on Debian or Ubuntu, install `libopenblas-serial-dev` and link against it

### 5.3 Verifying a mitigation

Run `treetime debug` on the affected system build after the change. Check for `num_threads` of 1 or `parallel_mode` of `sequential`. A container build uses its own library.

## 6. Proposals

### 6.1 System builds

The open options for system builds are to recommend `libopenblas-serial-dev` instead of `libopenblas-dev` or to limit OpenBLAS threads at startup. The developer guide documents the environment variable.

### 6.2 Near-term investigation

- [kb/issues/N-optimize-dense-iteration-slow.md](../issues/N-optimize-dense-iteration-slow.md): column compression for dense mode -- group identical alignment columns and weight by multiplicity. This is what v0 does. Would reduce L (and therefore wall time of marginal passes, GTR inference, and argmax) proportionally to alignment redundancy. For viral datasets, unique column count is typically 5-20% of L.

### 6.3 Longer-term

- Fast log/exp approximations -- libraries like SLEEF or hand-tuned polynomial approximations could reduce the 36% math primitive cost, at some precision trade-off. Needs error analysis for the marginal inference use case.
- Rayon task granularity -- 9.8% in work-stealing suggests tasks are too fine-grained. Batching nodes or columns into larger work units could reduce synchronization overhead.
