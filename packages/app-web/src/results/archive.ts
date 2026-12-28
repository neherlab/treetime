import { errorMessage } from "@neherlab/app-contracts";
import { makeZip } from "client-zip";

export async function zipOutputs(entries: readonly ArchiveEntry[]): Promise<Blob> {
  const reader = makeZip(entries.map(({ name, blob }) => ({ name, input: entryStream(name, blob) }))).getReader();
  const chunks: Uint8Array<ArrayBuffer>[] = [];

  for (let chunk = await reader.read(); !chunk.done; chunk = await reader.read()) {
    chunks.push(new Uint8Array(chunk.value));
  }

  return new Blob(chunks, { type: "application/zip" });
}

export async function prepareArchive(
  zip: () => Promise<Blob>,
  urls: ObjectUrls,
  signal: AbortSignal,
): Promise<ArchiveState> {
  try {
    const blob = await zip();

    signal.throwIfAborted();

    return { status: "ready", url: urls.createObjectURL(blob), size: blob.size };
  } catch (error: unknown) {
    return { status: "failed", message: errorMessage(error) };
  }
}

function entryStream(name: string, blob: Blob): ReadableStream<Uint8Array> {
  const reader = blob.stream().getReader();

  return new ReadableStream({
    pull: async (controller) => {
      try {
        const chunk = await reader.read();

        if (chunk.done) {
          controller.close();
        } else {
          controller.enqueue(chunk.value);
        }
      } catch (error: unknown) {
        controller.error(new Error(`the output file ${name} cannot be read: ${errorMessage(error)}`, { cause: error }));
      }
    },
    cancel: async (reason) => reader.cancel(reason),
  });
}

export interface ArchiveEntry {
  name: string;
  blob: Blob;
}

export type ArchiveState =
  | { status: "idle" }
  | { status: "building" }
  | { status: "ready"; url: string; size: number }
  | { status: "failed"; message: string };

export interface ObjectUrls {
  createObjectURL(blob: Blob): string;
  revokeObjectURL(url: string): void;
}
