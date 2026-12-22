# The runs folder grows without retention or quota

The server and the desktop app never delete finished runs and have no limit on the number of runs or on the size of the runs folder. One ancestral run of `data/sc2/2844` writes about 200 MB of outputs. The disk fills over time, and on a self-hosted server that several people use, anyone with access can fill it by starting runs in a loop. The API and the apps also offer no way to delete a run, so a person must remove run folders by hand. The hosted web app is not affected on disk, because the static web2 build keeps its runs in the memory of the tab.

> [!WARNING]
> **Needs review.** The `sc2/2844` figure here comes from an earlier version of that dataset: a tree with branch lengths in years and an alignment with 340 sequences without a tip. The dataset now holds 2504 genomes on a tree with branch lengths in substitutions per site (`data/sc2/2844/README.md`). Measure the figure again before relying on it.

## Evidence

- `RunStore` in `packages/app-backend/src/runs/store.rs` creates one folder per run under `--runs-dir`. Its only removal is `RunStore::remove_unstarted()` [packages/app-backend/src/runs/store.rs#L134-L145](../../packages/app-backend/src/runs/store.rs#L134-L145), which deletes runs that were created for an upload and never started. `RunManager::open()` calls it once at startup for runs older than one day [packages/app-backend/src/runs/manager.rs#L57-L59](../../packages/app-backend/src/runs/manager.rs#L57-L59). Runs that started are never removed, by age or by size
- The upload limit (`--max-upload-size`, 1 GiB per run by default) bounds the inputs of one run, not the outputs or the number of runs
- `packages/app-server/src/routes.rs` registers no operation that deletes a run

## Possible changes

- A quota on the total size of the runs folder: new runs are refused with a clear error when it is full
- Retention that deletes finished runs older than a set age, except pinned runs
- An operation that deletes one run, for the person who no longer needs it

A quota and a retention must be off by default, because local and desktop users keep their runs.

> [!IMPORTANT]
> **Decision required.** The limits are not chosen. Open choices: a quota, an age-based retention, or both, as options of a self-hosted server; whether the UI warns before a run is removed; and whether the apps let a person delete a run. Evidence: one large run writes about 200 MB, and the server has no other bound on the runs folder.
