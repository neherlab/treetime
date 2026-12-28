import type { WebCommand } from "@neherlab/app-contracts";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import { defaultConfig, resetValue } from "@neherlab/app-ui/settings/config";
import { withSetting } from "@neherlab/app-ui/settings/json";

import type { Draft, DraftSource } from "../preferences/schema";
import { type ParkedCodings, parkedAnnotationPaths } from "../settings/partitionModes";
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

export function keptFiles(
  draft: Pick<Draft, "config" | "sources">,
  parked: ParkedCodings,
  files: Readonly<Record<string, InputFile>>,
): Record<string, InputFile> {
  const named = new Set([
    ...Object.values(draft.sources).flatMap((source) => source.files.map(({ name }) => name)),
    ...parkedAnnotationPaths(draft.config, parked),
  ]);

  return Object.fromEntries(Object.entries(files).filter(([name]) => named.has(name)));
}

export function restoredDraft(draft: Draft): Draft {
  const dropped = Object.entries(draft.sources).filter(([, source]) => source.origin === "file");
  const keys = new Set(dropped.map(([key]) => key));

  const config = commandSettings(draft.command)
    .settings.filter((spec) => spec.role === "input" && keys.has(spec.key))
    .reduce((current, spec) => withSetting(current, spec.key, resetValue(spec)), draft.config);

  const sources = Object.fromEntries(Object.entries(draft.sources).filter(([key]) => !keys.has(key)));

  return {
    ...draft,
    config,
    sources,
    dropped: { ...draft.dropped, ...Object.fromEntries(dropped.map(([key, source]) => [key, source.label])) },
  };
}

export function withoutDropped(draft: Draft, keys: readonly string[]): Draft {
  return {
    ...draft,
    dropped: Object.fromEntries(Object.entries(draft.dropped).filter(([key]) => !keys.includes(key))),
  };
}

export function exampleFiles(sources: Readonly<Record<string, DraftSource>>): Array<{ name: string; data: string }> {
  return Object.values(sources).flatMap((source) =>
    source.files.flatMap(({ name, data }) => (data === undefined ? [] : [{ name, data }])),
  );
}

export function droppedFilesText(labels: readonly string[]): string {
  return `${labels.join(", ")} ${labels.length === 1 ? "is" : "are"} no longer in this tab, so the form left ${labels.length === 1 ? "it" : "them"} out. Add ${labels.length === 1 ? "it" : "them"} again.`;
}
