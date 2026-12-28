import type { ArchiveEntry } from "../../results/archive";
import { connectRpc, type WorkerPort, workerError } from "../rpc";
import { type ZipFunctions, type ZipPageFunctions } from "./protocol";

export async function zipInWorker(startWorker: () => WorkerPort, entries: readonly ArchiveEntry[]): Promise<Blob> {
  const worker = startWorker();
  const failed = Promise.withResolvers<never>();

  const rpc = connectRpc<ZipFunctions, ZipPageFunctions>(
    worker,
    {},
    {
      arguments: {},
      onProtocolError: (message) => {
        failed.reject(new Error(message));
      },
    },
  );

  worker.addEventListener("error", (event) => {
    event.preventDefault();
    failed.reject(new Error(event.message === "" ? "the ZIP worker stopped with an error" : event.message));
  });

  try {
    return await Promise.race([rpc.zip([...entries]), failed.promise]);
  } catch (error) {
    throw workerError(error);
  } finally {
    rpc.$close();
    worker.terminate();
  }
}
