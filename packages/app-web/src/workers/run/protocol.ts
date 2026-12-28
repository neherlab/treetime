import {
  type CommandOutcome,
  type JobEvent,
  type SparseConfig,
  type WebCommand,
  zCommandOutcome,
  zErrorResponse,
  zJobEvent,
  zSparseConfig,
  zWebCommand,
} from "@neherlab/app-contracts";
import * as z from "zod";

import type { NamedBlob } from "../files";
import type { ArgumentSchemas, ModuleErrorResponse } from "../rpc";

export const RUN_WORKER_NAME = "treetime-run";

export const moduleVariantSchema = z.enum(["single", "threaded"]);

const namedBlobSchema = z.strictObject({ name: z.string(), blob: z.instanceof(Blob) });

export const RUN_ARGUMENTS: ArgumentSchemas<RunFunctions> = {
  start: z.tuple([z.instanceof(WebAssembly.Module), moduleVariantSchema, z.number().int().positive()]),
  run: z.tuple([z.strictObject({ command: zWebCommand, config: zSparseConfig, inputs: z.array(namedBlobSchema) })]),
};

export const RUN_PAGE_ARGUMENTS: ArgumentSchemas<RunPageFunctions> = {
  event: z.tuple([zJobEvent]),
  output: z.tuple([z.strictObject({ path: z.string(), blob: z.instanceof(Blob) })]),
  done: z.tuple([zCommandOutcome]),
  failed: z.tuple([zErrorResponse]),
  crashed: z.tuple([z.string()]),
};

export type ModuleVariant = z.infer<typeof moduleVariantSchema>;

export interface RunFunctions {
  start(module: WebAssembly.Module, variant: ModuleVariant, jobs: number): Promise<void>;
  run(job: RunJob): void;
}

export interface RunPageFunctions {
  event(event: JobEvent): void;
  output(file: DeliveredFile): void;
  done(outcome: CommandOutcome): void;
  failed(error: ModuleErrorResponse): void;
  crashed(message: string): void;
}

export interface RunJob {
  command: WebCommand;
  config: SparseConfig;
  inputs: NamedBlob[];
}

export interface DeliveredFile {
  path: string;
  blob: Blob;
}
