import type { JsonValue, SettingSpec, SparseConfig, WebCommand } from "@neherlab/app-contracts";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import { defaultConfig, resetValue } from "@neherlab/app-ui/settings/config";
import { isJsonObject, withSetting } from "@neherlab/app-ui/settings/json";

import type { Draft, DraftSource } from "../preferences/schema";
import { itemForm, itemPaths, itemValue } from "../settings/alignmentItems";
import { settingPaths } from "../settings/inputs";
import { codingItem, type ParkedCodings, parkedAnnotationPaths } from "../settings/partitionModes";
import type { InputFile } from "./runs";

export function freshDraft(command: WebCommand): Draft {
  return {
    command,
    config: defaultConfig(commandSettings(command).settings),
    sources: {},
    dropped: {},
    view: "main",
    search: "",
    changed_only: false,
    code_format: "cli",
  };
}

export function ownedDraft(
  draft: Draft,
  parked: ParkedCodings,
  files: Readonly<Record<string, InputFile>>,
): OwnedDraft {
  const specs = settingsByKey(draft.command);
  const named = namedFiles(draft, parked);

  const sources = Object.fromEntries(
    Object.entries(draft.sources).filter(([key, source]) =>
      ownsSource(specs.get(key), draft.config[key], source, named),
    ),
  );

  return {
    draft: { ...draft, sources },
    files: Object.fromEntries(Object.entries(files).filter(([name]) => named.has(name))),
  };
}

export function namedFiles(draft: Pick<Draft, "command" | "config" | "sources">, parked: ParkedCodings): Set<string> {
  return new Set([
    ...commandSettings(draft.command).settings.flatMap((spec) => {
      if (spec.role === "input") {
        return settingPaths(draft.config[spec.key]);
      }

      return spec.role === "input-template" ? sourceNames(draft.sources[spec.key]) : [];
    }),
    ...parkedAnnotationPaths(draft.config, parked),
  ]);
}

export function takenFiles(
  draft: Pick<Draft, "config" | "sources">,
  files: Readonly<Record<string, InputFile>>,
  replaced: readonly string[],
): Record<string, InputFile> {
  const freed = new Set(
    replaced.flatMap((key) => [...sourceNames(draft.sources[key]), ...settingPaths(draft.config[key])]),
  );

  return Object.fromEntries(Object.entries(files).filter(([name]) => !freed.has(name)));
}

export function restoredDraft(draft: Draft): Draft {
  const lost = new Set(
    Object.values(draft.sources).flatMap((source) =>
      source.files.flatMap(({ name, data }) => (data === undefined ? [name] : [])),
    ),
  );

  const dropped = Object.entries(draft.sources).flatMap(([key, source]) => {
    const names = source.files.filter(({ name }) => lost.has(name));

    if (names.length === 0) {
      return [];
    }

    const label = names.length === source.files.length ? source.label : names.map(({ name }) => name).join(", ");

    return [[key, label] as const];
  });

  const sources = Object.fromEntries(
    Object.entries(draft.sources).flatMap(([key, source]) => {
      const files = source.files.filter(({ name }) => !lost.has(name));

      return source.files.length > 0 && files.length === 0 ? [] : [[key, { ...source, files }]];
    }),
  );

  return {
    ...draft,
    config: withoutFiles(draft.command, draft.config, lost, new Set(dropped.map(([key]) => key))),
    sources,
    dropped: { ...draft.dropped, ...Object.fromEntries(dropped) },
  };
}

export function withoutDropped(draft: Draft, keys: readonly string[]): Draft {
  return {
    ...draft,
    dropped: Object.fromEntries(Object.entries(draft.dropped).filter(([key]) => !keys.includes(key))),
  };
}

export function exampleFiles(sources: Readonly<Record<string, DraftSource>>): ExampleFile[] {
  const byName = new Map(
    Object.values(sources).flatMap((source) =>
      source.files.flatMap(({ name, data }) => (data === undefined ? [] : [[name, { name, data }] as const])),
    ),
  );

  return [...byName.values()];
}

export function droppedFilesText(labels: readonly string[]): string {
  return `${labels.join(", ")} ${labels.length === 1 ? "is" : "are"} no longer in this tab, so the form left ${labels.length === 1 ? "it" : "them"} out. Add ${labels.length === 1 ? "it" : "them"} again.`;
}

export interface OwnedDraft {
  draft: Draft;
  files: Record<string, InputFile>;
}

export interface ExampleFile {
  name: string;
  data: string;
}

function settingsByKey(command: WebCommand): Map<string, SettingSpec> {
  return new Map(commandSettings(command).settings.map((spec) => [spec.key, spec]));
}

function ownsSource(
  spec: SettingSpec | undefined,
  value: JsonValue | undefined,
  source: DraftSource,
  named: ReadonlySet<string>,
): boolean {
  if (spec?.role === "input-template") {
    return true;
  }

  if (source.files.length === 0) {
    return spec?.role === "input" && value !== undefined;
  }

  return source.files.some(({ name }) => named.has(name));
}

function sourceNames(source: DraftSource | undefined): string[] {
  return (source?.files ?? []).map(({ name }) => name);
}

function withoutFiles(
  command: WebCommand,
  config: SparseConfig,
  lost: ReadonlySet<string>,
  droppedKeys: ReadonlySet<string>,
): SparseConfig {
  return commandSettings(command).settings.reduce((current, spec) => {
    const value = current[spec.key];

    if (value === undefined) {
      return current;
    }

    if (spec.role === "input-template") {
      return droppedKeys.has(spec.key) ? withSetting(current, spec.key, resetValue(spec)) : current;
    }

    if (spec.role !== "input" || settingPaths(value).every((path) => !lost.has(path))) {
      return current;
    }

    const kept = keptValue(value, lost);

    return withSetting(current, spec.key, kept ?? resetValue(spec));
  }, config);
}

function keptValue(value: JsonValue, lost: ReadonlySet<string>): JsonValue | undefined {
  if (!Array.isArray(value)) {
    return undefined;
  }

  const items = value.flatMap((item) => {
    if (itemPaths(item, "path").some((path) => lost.has(path))) {
      return [];
    }

    return itemPaths(item, "annotation").some((path) => lost.has(path)) ? [withoutAnnotation(item)] : [item];
  });

  return items.length === 0 ? undefined : items;
}

function withoutAnnotation(item: JsonValue): JsonValue {
  const form = itemForm(item);

  if (form !== undefined) {
    return itemValue(codingItem(form.map, {}, true));
  }

  if (!isJsonObject(item)) {
    return item;
  }

  const { annotation: _annotation, ...rest } = item;

  return rest;
}
