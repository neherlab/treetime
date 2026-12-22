# Marginal partition updates run in sequence

The CDS loop in `packages/treetime/src/ancestral/aa.rs` shares one random stream. The dense and sparse updates in `packages/treetime/src/partition/set.rs` sum likelihoods in partition order.

> [!IMPORTANT]
> **Investigation required.** Measure CPU use and peak memory with concurrent partitions and parallel graph scans before choosing a limit.

> [!IMPORTANT]
> **Decision required.** Keep serial updates or bound the number in flight? Decide whether to share the thread budget or expose a separate limit, and whether to retain the ordered sampling stream or change seeded results.

[kb/proposals/parallelize-multi-partition-marginal-reconstruction.md](../proposals/parallelize-multi-partition-marginal-reconstruction.md)
