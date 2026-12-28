import type { ArchiveEntry } from "../../results/archive";
import { connectRpc, type WorkerPort, workerError } from "../rpc";
import { ZIP_PAGE_ARGUMENTS, type ZipFunctions, type ZipPageFunctions } from "./protocol";

export async function zipInWorker(
  startWorker: () => WorkerPort,
  entries: readonly ArchiveEntry[],
  signal: AbortSignal,
): Promise<Blob> {
  signal.throwIfAborted();

  const worker = startWorker();
  const failed = Promise.withResolvers<never>();

  const stop = (message: string): void => {
    failed.reject(new Error(`the ZIP worker stopped: ${message}`));
  };

  const rpc = connectRpc<ZipFunctions, ZipPageFunctions>(
    worker,
    { crashed: stop },
    { arguments: ZIP_PAGE_ARGUMENTS, onProtocolError: stop },
  );

  worker.addEventListener("error", (event) => {
    event.preventDefault();
    stop(event.message === "" ? "the worker failed with an error" : event.message);
  });

  const onAbort = (): void => {
    failed.reject(signal.reason);
  };

  signal.addEventListener("abort", onAbort, { once: true });

  try {
    return await Promise.race([rpc.zip([...entries]), failed.promise]);
  } catch (error) {
    throw workerError(error);
  } finally {
    signal.removeEventListener("abort", onAbort);
    rpc.$close();
    worker.terminate();
  }
}
