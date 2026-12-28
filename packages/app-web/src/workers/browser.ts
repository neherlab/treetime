import wasmUrl from "@neherlab/app-wasm/app_wasm.wasm?url";
import threadedWasmUrl from "@neherlab/app-wasm/threads/app_wasm.wasm?url";

import type { ArchiveEntry } from "../results/archive";
import { compileWasm } from "./compile";
import { QueryWorker } from "./query/client";
import { QUERY_WORKER_NAME } from "./query/protocol";
import { RunHost } from "./run/host";
import { RUN_WORKER_NAME } from "./run/protocol";
import { chooseRunThreads } from "./threads";
import { zipInWorker } from "./zip/client";
import { ZIP_WORKER_NAME } from "./zip/protocol";

export function browserWorkers(jobs: number): Workers {
  const single = once(async () => compileWasm(wasmUrl));

  const { threadedWasmUrl: threaded, warning } = chooseRunThreads(
    jobs,
    globalThis,
    new URL(threadedWasmUrl, globalThis.location.href).href,
  );

  if (warning !== undefined) {
    console.warn(`[TreeTime] ${warning}`);
  }

  return {
    query: new QueryWorker({
      startWorker: () =>
        new Worker(new URL("query/worker.ts", import.meta.url), { type: "module", name: QUERY_WORKER_NAME }),
      module: single,
    }),
    runs: new RunHost({
      startWorker: () =>
        new Worker(new URL("run/worker.ts", import.meta.url), { type: "module", name: RUN_WORKER_NAME }),
      modules: { single, threaded: threaded === undefined ? undefined : once(async () => compileWasm(threaded)) },
      jobs,
    }),
    zip: async (entries, signal) =>
      zipInWorker(
        () => new Worker(new URL("zip/worker.ts", import.meta.url), { type: "module", name: ZIP_WORKER_NAME }),
        entries,
        signal,
      ),
  };
}

export interface Workers {
  query: QueryWorker;
  runs: RunHost;
  zip: (entries: readonly ArchiveEntry[], signal: AbortSignal) => Promise<Blob>;
}

function once<T>(load: () => Promise<T>): () => Promise<T> {
  let loaded: Promise<T> | undefined;

  return () => {
    loaded ??= load();
    loaded.catch(() => {
      loaded = undefined;
    });

    return loaded;
  };
}
