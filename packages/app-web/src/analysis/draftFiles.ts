import type { JsonValue, SparseConfig, WebCommand } from "@neherlab/app-contracts";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";

import type { DraftOrigin, DraftSource } from "../preferences/schema";
import { settingPaths } from "../settings/inputs";
import { inputFile, type InputFile } from "../store/runs";

export function attachedFiles(files: readonly File[], taken: Readonly<Record<string, InputFile>>): InputFile[] {
  const names = uniqueNames(
    files.map((file) => file.name),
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

export function fileSource(
  files: readonly InputFile[],
  origin: DraftOrigin,
  data: ReadonlyMap<string, string> = new Map(),
): DraftSource {
  return {
    label: files.map(({ blob, name }) => (blob instanceof File ? blob.name : name)).join(", "),
    origin,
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
  origin: DraftOrigin,
  data: ReadonlyMap<string, string> = new Map(),
): Record<string, DraftSource> {
  const assignments = inputAssignments(command, config, files);

  return Object.fromEntries(
    assignments.map(({ key, files: named, paths }) => [
      key,
      named.length === 0
        ? { label: paths.join(", "), origin: "config", files: [] }
        : { ...fileSource(named, origin, data), label: paths.join(", ") },
    ]),
  );
}

export function inputAssignments(
  command: WebCommand,
  config: SparseConfig,
  files: readonly InputFile[],
): InputAssignment[] {
  const byName = new Map(files.map((file) => [file.name, file]));

  const assignments = commandSettings(command).settings.flatMap((spec) => {
    const value = config[spec.key];
    const paths = settingPaths(value);

    return spec.role !== "input" || value === undefined || paths.length === 0
      ? []
      : [{ key: spec.key, value, paths, files: paths.flatMap((path) => optional(byName.get(path))) }];
  });

  const named = new Set(assignments.flatMap(({ paths }) => paths));
  const unnamed = files.filter((file) => !named.has(file.name));

  return assignments.map(({ key, value, paths, files: named }) => ({
    key,
    value,
    paths,
    files: [...named, ...unnamed],
  }));
}

export interface InputAssignment {
  key: string;
  value: JsonValue;
  paths: string[];
  files: InputFile[];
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
