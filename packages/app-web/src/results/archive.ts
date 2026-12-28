import { errorMessage } from "@neherlab/app-contracts";
import { downloadZip } from "client-zip";

export async function zipOutputs(entries: readonly ArchiveEntry[]): Promise<Blob> {
  return downloadZip(entries.map(({ name, blob }) => ({ name, input: blob }))).blob();
}

export async function prepareArchive(zip: () => Promise<Blob>, urls: ObjectUrls): Promise<ArchiveState> {
  try {
    const blob = await zip();

    return { status: "ready", url: urls.createObjectURL(blob), size: blob.size };
  } catch (error: unknown) {
    return { status: "failed", message: errorMessage(error) };
  }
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
