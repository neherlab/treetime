# CI compiler caches are evicted by the repository cache limit

## Summary

Each CI job saves its own kache store with `actions/cache` (`.github/actions/prepare/action.yml`, key `kache-store-<job>-<image>-...`). The stores of one push to `rust` together exceed the 10 GB that GitHub keeps per repository by default. When the limit is reached, GitHub deletes the entries with the oldest last access first, so the stores of the check jobs, the web build, and the release builds evict each other. A job whose store was evicted compiles from scratch.

The cost is large: the `Check (clippy)` job took 242 s with its store and 1176 s after its store was evicted, 19 minutes after the previous run had used it.

## Causes

- **The stores of one push exceed the budget.** `clippy` 1.26 GB, `tests` 4.31 GB, `generated files` 3.71 GB, `web2` 0.89 GB, and eight release targets of about 0.57 GB each (4.5 GB) add up to about 14.7 GB
- **Workspace crates fill most of the large stores.** A source change gives every dependent workspace crate a new cache key, while a third-party crate keeps its key until `Cargo.lock` or the toolchain changes. `actions/cache` saves a store only when its key is new, so the saved store is the state of the first run after a lockfile change, and its workspace entries go stale with the next source changes
- **The release stores are saved twice.** The scheduled nightly runs on the default branch `master`, which cannot restore caches of `rust`, so it saves its own copy of each release store under the same key. Pushes to `rust` read the `master` copies, and save copies of their own whenever the `master` ones are missing

## Evidence

- Repository cache usage on Sat 12 Dec 2026: 9.73 GB in 29 entries (`gh api repos/neherlab/treetime/actions/cache/usage`). Release stores under `refs/heads/master`: 8 entries, 4.53 GB; under `refs/heads/rust`: 5 entries with the same keys, 2.81 GB. The `tests` and `generated files` stores of `rust` were already evicted
- CI run of Fri 11 Dec 2026, 12:17 UTC: `Check (clippy)` logged `Cache not found` for its key prefix, while the runs at 10:06 and 11:58 UTC had finished `Check (clippy)` with success
- `Check (clippy)` durations: 242 s (11:58 UTC, store found), 1176 s (12:17 UTC, store missing)
- Cold build of each check group at commit `1ae952278` on a build host, each with an empty store, read from the `entries`, `entry_blobs`, and `blobs` tables of the kache index (`registry_package` is set for third-party crates; compile time is CPU time):

| Store                                                      | Workspace entries | Third-party entries | Compressed, whole store | Compressed, third-party only |
| ---------------------------------------------------------- | ----------------- | ------------------- | ----------------------- | ---------------------------- |
| `tests` (`build-1.99.1`)                                   | 14.63 GB, 828 s   | 5.24 GB, 3526 s     | 3.58 GB                 | 0.81 GB                      |
| `generated` (`build-1.99.1`)                               | 7.35 GB, 591 s    | 8.80 GB, 4366 s     | 3.10 GB                 | 1.28 GB                      |
| `clippy` (`clippy-1.99.1` and `clippy-nightly-2026-08-15`) | 0.47 GB, 400 s    | 5.22 GB, 3623 s     | 0.95 GB                 | 0.85 GB                      |

Note. Compressed with `zstd -T0 --long=30`, as `actions/cache` compresses. The cold stores compress to about 80 % of the CI entries (4.31, 3.71, and 1.26 GB); a CI store that was saved on top of an older store restored by key prefix also holds the older entries.

- The `tests` and `generated` stores share 3.94 GB of their 32.0 GB of blobs, so one shared store would be 11 % smaller than the two
- GitHub documentation: [dependency caching, usage limits and eviction policy](https://docs.github.com/en/actions/reference/workflows-and-actions/dependency-caching)

## Fix direction

> [!IMPORTANT]
> **Decision required.** The stores must fit the cache budget together. The choices are independent:
>
> - **Store content**: keep all entries, or remove the workspace crates (`kache purge --crate-name <crate>` for each workspace member) before the store is saved. Third-party only, the three native check stores shrink from 9.3 GB in CI to about 3 GB (2.94 GB in the cold build) and keep 81 to 90 % of the cached compile time of a cold build
> - **Release store copies**: keep both copies; save only from `master` and restore without saving on `rust` (pushes to `rust` read the `master` copies, and miss after a lockfile change until the next nightly); save only from `rust` and restore without saving on `master` (the nightly then always builds cold, because `master` cannot read caches of `rust`); or make `rust` the default branch, so its caches are readable from every branch
> - **Budget**: keep the 10 GB default, or raise the limit in the Actions settings. Usage above 10 GB is billed
> - **Storage**: keep `actions/cache`, or let kache fetch single entries from a remote (S3, GCS, or an OCI registry such as GHCR) during the build, which has no 10 GB limit and no per-branch copies. Its configuration, credentials, the read-only mode of pull requests, and its speed against one archive are not yet tested
>
> Sharing one store between `tests` and `generated` saves 11 % and is not among the choices.

> [!IMPORTANT]
> **Investigation required.** The hit rate of the workspace entries of a saved store on later commits is not measured. The `hit_count` and `last_accessed` columns of the kache index of a CI store, read after a warm run on a later commit, would show it.
