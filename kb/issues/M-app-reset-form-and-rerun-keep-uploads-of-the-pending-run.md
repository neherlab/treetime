# Reset form and Rerun keep the uploads of the pending run

The apps upload the input files of a new analysis into a run that is created and not started (status `created`), the pending upload run of the draft. "Reset form" replaces the draft with a fresh one and drops `upload_run_id`, but releases none of the uploads of that run. The next upload creates a new pending run, and the old run keeps its files. A rerun of an earlier run replaces the draft in the same way and also drops `upload_run_id` without a release.

In the server and the desktop app, the files stay on disk until the run manager next opens the runs folder and removes unstarted runs older than one day. In web2, the runs folder lives in the memory of the back-end worker for the life of the tab, so every reset after a large upload keeps that upload in memory until the page reloads. One run accepts up to 1 GiB of uploads (`DEFAULT_MAX_UPLOAD_SIZE` in `packages/app-server/src/state.rs`).

## Evidence

- `reset()` of the draft store replaces the draft and clears the selections without releasing uploads [packages/app-ui/src/store/draft.ts#L91-L99](../../packages/app-ui/src/store/draft.ts#L91-L99)
- `useRerun()` loads a draft without the `upload_run_id` of the current draft and releases nothing [packages/app-ui/src/runs/useRerun.ts#L14-L28](../../packages/app-ui/src/runs/useRerun.ts#L14-L28)
- A loaded config does not have this gap: `useConfigLoader()` keeps `upload_run_id` and releases the uploads that the new draft does not use [packages/app-ui/src/analysis/useConfigLoader.ts#L83-L90](../../packages/app-ui/src/analysis/useConfigLoader.ts#L83-L90)
- The upload code releases an upload only while the draft still names its run: `releaseFromPendingRun()` returns when `upload_run_id` differs [packages/app-ui/src/analysis/useRunUploads.ts#L42-L49](../../packages/app-ui/src/analysis/useRunUploads.ts#L42-L49). An example config that is still loading when the user resets the form leaves its uploaded files in the old run for the same reason
- `RunManager::open()` removes unstarted runs created more than `UNSTARTED_RUN_LIFETIME` (one day) before it opens [packages/app-backend/src/runs/manager.rs#L41](../../packages/app-backend/src/runs/manager.rs#L41), [#L58](../../packages/app-backend/src/runs/manager.rs#L58)
- web2 keeps runs in the memory of the tab: [kb/decisions/app-web2-wasm-worker-back-end.md](../decisions/app-web2-wasm-worker-back-end.md)

> [!IMPORTANT]
> **Investigation required.** Measure the memory of the web2 back-end worker after several resets that each follow an upload of a large alignment (for example `sc2/5100`), to find whether the kept uploads can approach the 4 GiB limit of the module.

## Fix direction

Release the uploads of the pending run when the form resets or a rerun replaces the draft (or delete the unstarted run), in one place for both paths, so every app frees them at once.

## Validation

- After a reset and after a rerun of a draft that holds uploads, the back end receives a release of each upload of the old run

## Proposed implementation plan

1. Move the release of a pending run into the owner of the draft: when `reset()` or `load()` of `useDraftStore` drops the old `upload_run_id`, release every upload of that run through the same request that `release` in [packages/app-ui/src/analysis/useRunUploads.ts#L33](../../packages/app-ui/src/analysis/useRunUploads.ts#L33) sends, after the draft is replaced. Removing the whole unstarted run in one request is the better unit, but the API has no such operation: `packages/app-server/src/routes.rs` offers only the release of one upload (`runsReleaseInput`)
2. Leave `releaseFromPendingRun()` unchanged: a late example-config upload to the old run then needs the same release, so the store records the released run id and releases a late upload to it at once
3. Tests: a store test in Node (`packages/app-ui/src/store/__tests__/`) with the back end mocked at the network boundary (MSW): reset and rerun of a draft with uploads each send one release of every upload of the old run. Oracle: the contract of the fix direction. See red: remove the release call
4. The open investigation of the web2 memory stays separate; the fix frees the memory either way

### Plan validation

- `just typecheck`, `just lint-ts`, `just test-ts` pass
