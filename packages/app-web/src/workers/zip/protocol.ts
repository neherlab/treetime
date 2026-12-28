import * as z from "zod";

import type { ArchiveEntry } from "../../results/archive";
import type { ArgumentSchemas } from "../rpc";

export const ZIP_WORKER_NAME = "treetime-zip";

export const ZIP_ARGUMENTS: ArgumentSchemas<ZipFunctions> = {
  zip: z.tuple([z.array(z.strictObject({ name: z.string(), blob: z.instanceof(Blob) }))]),
};

export interface ZipFunctions {
  zip(entries: ArchiveEntry[]): Promise<Blob>;
}

export type ZipPageFunctions = Record<never, never>;
