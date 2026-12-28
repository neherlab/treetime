import type { JsonValue, SparseConfig, WebCommand } from "@neherlab/app-contracts";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import { isString, sameJson } from "@neherlab/app-ui/settings/json";

import type { Draft, DraftSource } from "../preferences/schema";
import { settingPaths } from "../settings/inputs";
import { inputFile, type InputFile } from "../store/runs";

export function attachedFiles(
  files: readonly File[],
  taken: Readonly<Record<string, InputFile>>,
  folder = "",
): InputFile[] {
  const names = uniqueNames(
    files.map((file) => `${folder}${file.name}`),
    new Set(Object.keys(taken)),
  );

  return files.map((file, index) => inputFile(names[index] ?? file.name, file));
}

export function fileValue(files: readonly InputFile[], list: boolean): JsonValue | undefined {
  const names = files.map(({ name }) => name);

  if (names.length === 0) {
    return undefined;
  }

  return list ? names : names[0];
}

export function fileSource(files: readonly InputFile[], data: ReadonlyMap<string, string> = new Map()): DraftSource {
  return {
    label: files.map(({ blob, name }) => (blob instanceof File ? blob.name : name)).join(", "),
    size: files.reduce((total, { blob }) => total + blob.size, 0),
    files: files.map(({ name }) => {
      const path = data.get(name);

      return path === undefined ? { name } : { name, data: path };
    }),
  };
}

export function inputSources(
  command: WebCommand,
  config: SparseConfig,
  files: readonly InputFile[],
  data: ReadonlyMap<string, string> = new Map(),
): Record<string, DraftSource> {
  return Object.fromEntries(
    inputAssignments(command, config, files).map(({ key, files: named, paths }) => [
      key,
      named.length === 0
        ? { label: paths.join(", "), files: [] }
        : { ...fileSource(named, data), label: paths.join(", ") },
    ]),
  );
}

export function loadedSources(load: SourceLoad): Draft["sources"] {
  const { command, config, draft, files } = load;

  if (files.brought) {
    return inputSources(command, config, files.inputs, files.data);
  }

  const roles = new Map(commandSettings(command).settings.map((spec) => [spec.key, spec.role]));
  const loaded = inputSources(command, config, files.inputs, draftData(draft.sources));

  return {
    ...draft.sources,
    ...Object.fromEntries(
      Object.entries(loaded).map(([key, source]) => {
        const previous = draft.sources[key];
        const kept = roles.get(key) === "input-template" || sameJson(config[key], draft.config[key]);

        return [key, kept && previous !== undefined ? previous : source];
      }),
    ),
  };
}

export function inputAssignments(
  command: WebCommand,
  config: SparseConfig,
  files: readonly InputFile[],
): InputAssignment[] {
  const byName = new Map(files.map((file) => [file.name, file]));
  const specs = commandSettings(command).settings;

  const assignments = specs.flatMap((spec) => {
    const value = config[spec.key];
    const paths = settingPaths(value);

    return spec.role !== "input" || value === undefined || paths.length === 0
      ? []
      : [{ key: spec.key, value, paths, files: paths.flatMap((path) => optional(byName.get(path))) }];
  });

  const named = new Set(assignments.flatMap(({ paths }) => paths));
  const unnamed = files.filter((file) => !named.has(file.name));

  const templates = specs.flatMap((spec) => {
    const value = config[spec.key];

    return spec.role !== "input-template" || !isString(value) || unnamed.length === 0
      ? []
      : [{ key: spec.key, value, paths: [value], files: unnamed }];
  });

  return [...assignments, ...templates];
}

export interface SourceLoad {
  command: WebCommand;
  config: SparseConfig;
  draft: Pick<Draft, "config" | "sources">;
  files: LoadedFiles;
}

export type LoadedFiles =
  | { brought: true; inputs: readonly InputFile[]; data: ReadonlyMap<string, string> }
  | { brought: false; inputs: readonly InputFile[] };

export interface InputAssignment {
  key: string;
  value: JsonValue;
  paths: string[];
  files: InputFile[];
}

function draftData(sources: Readonly<Record<string, DraftSource>>): Map<string, string> {
  return new Map(
    Object.values(sources).flatMap((source) =>
      source.files.flatMap(({ name, data }) => (data === undefined ? [] : [[name, data] as const])),
    ),
  );
}

function uniqueNames(names: readonly string[], taken: Set<string>): string[] {
  return names.map((name) => {
    let candidate = name;

    for (let folder = 2; taken.has(candidate); folder += 1) {
      candidate = `${String(folder)}/${name}`;
    }

    taken.add(candidate);

    return candidate;
  });
}

function optional<T>(value: T | undefined): T[] {
  return value === undefined ? [] : [value];
}
