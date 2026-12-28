# Smoke case `optimize/mpox/clade-ii/100/dense` fails at random under an 8 GiB memory budget

## Problem

`dev/smoke` limits the data segment of each case to the memory budget (`ulimit -d` in the `cmd.sh` of the case). Under a budget of 8 GiB, dense `optimize` on `data/mpox/clade-ii/100` (198 sequences, 197209 columns) passes in some runs and fails in others with the same binary. The failure takes a different form in each run: a Rust allocation failure (`memory allocation of N bytes failed`, SIGABRT), an OpenBLAS allocation failure (`OpenBLAS error: Memory allocation still failed after 10 retries, giving up.`, exit code 1), or a segmentation fault after the same OpenBLAS message.

A comparison of two snapshots then reports the case as `still-failing`, `fixed`, or `regressed` by chance, and a case that passes in only one of the two snapshots has no output comparison. The case is not declared as an expected failure in `dev/smoke.toml`.

## Evidence

Quick tier runs on a build host with 8 concurrent cases and `--memory-budget 8`, Mon 28 Dec 2026:

| Snapshot | Status | Wall | Peak RSS |
| --- | --- | ---: | ---: |
| `rust` `dcbc2c7` | failed, SIGABRT (Rust allocation failure) | 10.9 s | 3.9 GB |
| `dcbc2c7` + one-pass variable-site count | failed, exit 1 (OpenBLAS allocation failure) | 7.4 s | 4.9 GB |
| the same + parallel transition counts, first run | passed | 27.0 s | 5.1 GB |
| the same + parallel transition counts, second run (same source after `rustfmt`) | failed, SIGSEGV after the OpenBLAS allocation failure | 16.6 s | |

Run alone under a budget of 12 GiB, the case passes for `rust` `dcbc2c7` and for the last binary above, with identical outputs.

The peak RSS stays below 5.2 GB in every run, so the limit is reached by address space that the process reserves beyond its resident pages. The dense profile arrays of this dataset take about 5 GB ([N-ancestral-dense-messages-fill-memory-through-first-touch-page-faults.md](N-ancestral-dense-messages-fill-memory-through-first-touch-page-faults.md)).

> [!IMPORTANT]
> **Investigation required.** The share of the data segment that the allocator retains, the OpenBLAS buffers of each thread, and the thread stacks take at the moment of failure is not measured. Record `VmData` and `VmRSS` from `/proc/<pid>/status` during a run under the limit, with the thread counts of rayon and OpenBLAS.

## Fix direction

- Give the case a memory budget that covers its peak data segment, or declare it as an expected failure with a reason that names this issue, so that every comparison reports it the same way
- Make the allocation failure inside OpenBLAS end the run with an error instead of a segmentation fault

## Validation

Five quick tier runs of the same binary under the same budget report the same status for this case.
