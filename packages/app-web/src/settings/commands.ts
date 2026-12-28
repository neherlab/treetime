import type { WebCommand, RunRecord, SparseConfig } from "@neherlab/app-contracts";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import { carryOverConfig } from "@neherlab/app-ui/settings/config";

type ConfigOf<C extends WebCommand> = Extract<RunRecord, { command: C }>["config"];

export type SettingKey<C extends WebCommand> = keyof ConfigOf<C> & string;

export const COMMAND_VERBS: Record<WebCommand, string> = {
  timetree: "Run time tree",
  clock: "Run clock check",
  ancestral: "Reconstruct sequences",
  optimize: "Optimize branch lengths",
  prune: "Prune tree",
  build: "Build tree",
};

export function carryOverDraft<Source>(
  target: WebCommand,
  source: WebCommand,
  config: SparseConfig,
  sources: Readonly<Record<string, Source>>,
): CarriedDraft<Source> {
  const targetSpecs = commandSettings(target).settings;
  const keys = new Set(targetSpecs.map((spec) => spec.key));

  return {
    config: carryOverConfig(targetSpecs, commandSettings(source).settings, config),
    sources: Object.fromEntries(Object.entries(sources).filter(([key]) => keys.has(key))),
  };
}

export function commandSwitchNote(requested: WebCommand, loaded: WebCommand): string | undefined {
  return requested === loaded ? undefined : `Switched to ${commandSettings(loaded).title}`;
}

export interface CarriedDraft<Source> {
  config: SparseConfig;
  sources: Record<string, Source>;
}
