import {
  type CheckConfigRequest,
  type CheckConfigResponse,
  type CheckInputsRequest,
  type CladeInRuns,
  type InputFacts,
  type RunComparison,
  type RunView,
  type SparseConfig,
  type VersionInfo,
  type WebCommand,
  zCheckConfigRequest,
  zCheckInputsRequest,
  zSparseConfig,
  zWebCommand,
} from "@neherlab/app-contracts";
import * as z from "zod";

import type { NamedBlob } from "../files";
import type { ArgumentSchemas } from "../rpc";

export const QUERY_WORKER_NAME = "treetime-query";

const namedBlobSchema = z.strictObject({ name: z.string(), blob: z.instanceof(Blob) });

const runFilesSchema = z.strictObject({
  command: zWebCommand,
  config: zSparseConfig,
  outputs: z.array(namedBlobSchema),
});

const comparedRunSchema = z.strictObject({
  command: zWebCommand,
  config: zSparseConfig,
  inputs: z.record(z.string(), z.string()),
  duplicate_key: z.string(),
  outputs: z.array(namedBlobSchema).optional(),
});

const cladeSearchSchema = z.strictObject({
  run: runFilesSchema,
  node: z.string(),
  others: z.array(z.strictObject({ id: z.string(), title: z.string(), run: runFilesSchema })),
});

export const QUERY_ARGUMENTS: ArgumentSchemas<QueryFunctions> = {
  start: z.tuple([z.instanceof(WebAssembly.Module)]),
  checkConfig: z.tuple([zCheckConfigRequest]),
  checkInputs: z.tuple([zCheckInputsRequest, z.array(namedBlobSchema)]),
  runResults: z.tuple([runFilesSchema]),
  compareRuns: z.tuple([comparedRunSchema, comparedRunSchema]),
  cladeInRuns: z.tuple([cladeSearchSchema]),
  versionInfo: z.tuple([]),
};

export const QUERY_PAGE_ARGUMENTS: ArgumentSchemas<QueryPageFunctions> = {
  crashed: z.tuple([z.string()]),
};

export interface QueryFunctions {
  start(module: WebAssembly.Module): Promise<void>;
  checkConfig(request: CheckConfigRequest): Promise<CheckConfigResponse>;
  checkInputs(request: CheckInputsRequest, inputs: NamedBlob[]): Promise<InputFacts>;
  runResults(run: RunFiles): Promise<RunView>;
  compareRuns(first: ComparedRunFiles, second: ComparedRunFiles): Promise<RunComparison>;
  cladeInRuns(search: CladeSearch): Promise<CladeInRuns>;
  versionInfo(): Promise<VersionInfo>;
}

export interface QueryPageFunctions {
  crashed(message: string): void;
}

export interface RunFiles {
  command: WebCommand;
  config: SparseConfig;
  outputs: NamedBlob[];
}

export interface ComparedRunFiles {
  command: WebCommand;
  config: SparseConfig;
  inputs: Record<string, string>;
  duplicate_key: string;
  outputs?: NamedBlob[] | undefined;
}

export interface CladeSearch {
  run: RunFiles;
  node: string;
  others: Array<{ id: string; title: string; run: RunFiles }>;
}
