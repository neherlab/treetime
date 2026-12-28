import {
  type WebCommand,
  type DataIndex,
  type IndexedConfig,
  type IndexedDataset,
  type IndexedFile,
  type InputKind,
  zDataIndex,
} from "@neherlab/app-contracts";
import { fuzzyFilter } from "@neherlab/app-ui/fuzzy";
import { commandSettings, isWebCommand } from "@neherlab/app-ui/settings/catalog";

import type { DraftSource } from "../preferences/schema";
import { ALIGNMENT_SETTING, ANNOTATION_SLOT, type ItemCoding } from "../settings/alignmentItems";
import { baseName, pathList } from "../settings/inputs";
import { itemKeys } from "../settings/partitionModes";
import type { DraftInput } from "./draftInputs";

const DATA_FOLDER = "data";

const FETCH_TIMEOUT_MS = 300_000;

export const DATA_INDEX_FILE = "index.json";

export function exampleDataUrl(base: string, path: string): string {
  const folder = base.endsWith("/") ? base : `${base}/`;

  return `${folder}${DATA_FOLDER}/${path.split("/").map(encodeURIComponent).join("/")}`;
}

export async function fetchExampleIndex(base: string, signal?: AbortSignal): Promise<DataIndex> {
  const response = await fetchExampleData(base, DATA_INDEX_FILE, signal);

  // oxlint-disable-next-line custom/no-contract-parse -- the index is a static file that the page fetches, so it enters the app untrusted
  return zDataIndex.parse(await response.json());
}

export async function fetchExampleFile(base: string, path: string): Promise<File> {
  const response = await fetchExampleData(base, path);

  return new File([await response.blob()], baseName(path));
}

export function appConfigs(index: DataIndex | undefined): AppConfig[] {
  return (index?.configs ?? []).filter((config): config is AppConfig => isWebCommand(config.command));
}

export function indexedDatasetInputs(dataset: IndexedDataset, command: WebCommand): ExampleInput[] {
  return commandSettings(command).inputs.flatMap((slot) => {
    const input = dataset.inputs.find((candidate) => candidate.kind === slot.kind);

    return input === undefined ? [] : [{ key: slot.kind, list: slot.list, path: input.path }];
  });
}

export function datasetDraft(inputs: readonly DraftInput[]): DatasetDraft {
  const annotation = inputs.find((input) => input.key === ANNOTATION_SLOT);
  const assignments = inputs.filter((input) => input.key !== ANNOTATION_SLOT);
  const [key] = itemKeys(ALIGNMENT_SETTING, assignments.find((input) => input.key === ALIGNMENT_SETTING)?.value);
  const [path] = pathList(annotation?.value);

  return annotation === undefined || key === undefined || path === undefined
    ? { assignments, parked: undefined }
    : {
        assignments,
        parked: { key, coding: { annotation: path }, source: annotation.source, files: annotation.files },
      };
}

export function matchingExampleFiles(files: readonly IndexedFile[], query: string): IndexedFile[] {
  return fuzzyFilter(files, query, (file) => file.path);
}

export type AppConfig = IndexedConfig & { command: WebCommand };

export interface ExampleInput {
  key: InputKind;
  list: boolean;
  path: string;
}

export interface DatasetDraft {
  assignments: DraftInput[];
  parked: { key: string; coding: ItemCoding; source: DraftSource; files: DraftInput["files"] } | undefined;
}

async function fetchExampleData(base: string, path: string, signal?: AbortSignal): Promise<Response> {
  const timeout = AbortSignal.timeout(FETCH_TIMEOUT_MS);

  const response = await fetch(exampleDataUrl(base, path), {
    signal: signal === undefined ? timeout : AbortSignal.any([signal, timeout]),
  });

  if (!response.ok) {
    throw new Error(`The example file ${path} cannot be read: HTTP ${response.status} ${response.statusText}`);
  }

  return response;
}
