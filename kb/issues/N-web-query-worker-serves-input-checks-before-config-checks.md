# Config checks wait behind input checks in the query worker

The page runs every query call one at a time in one single-threaded query worker (`packages/app-web/src/workers/query/worker.ts`): config checks, input checks, result views, comparisons, and the clade search. An input check reads every input file; on the 392 MB FASTA of `data/mpox/clade-ii/2000` it takes about 4 s. A config check that an edit starts during that time waits until the input check ends. When TanStack Query cancels a query whose inputs changed, the worker does not hear of it, so a stale call runs to its end and delays the calls behind it.

## Fix direction

Run the calls whose cost grows with the input (input checks, clade search) in a worker of their own, and end that worker when the query's `AbortSignal` aborts, so interactive config checks never wait behind them. Alternatively, skip queued calls whose query was cancelled before they start. Either changes the query worker design of [kb/decisions/web-app-webassembly-workers.md](../decisions/web-app-webassembly-workers.md), so it needs the approval of the user and an update of that file.
