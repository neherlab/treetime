import type {
  AncestralConfig,
  BuildConfig,
  ClockConfig,
  OptimizeConfig,
  PruneConfig,
  SparseConfig,
  TimetreeConfig,
  WebCommand,
} from "@neherlab/app-contracts";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import { carryOverConfig } from "@neherlab/app-ui/settings/config";

interface CommandConfigs {
  timetree: TimetreeConfig;
  optimize: OptimizeConfig;
  prune: PruneConfig;
  ancestral: AncestralConfig;
  clock: ClockConfig;
  build: BuildConfig;
}

type ConfigOf<C extends WebCommand> = CommandConfigs[C];

export type SettingKey<C extends WebCommand> = keyof ConfigOf<C> & string;

export const COMMAND_VERBS: Record<WebCommand, string> = {
  timetree: "Run time tree",
  clock: "Run clock check",
  ancestral: "Reconstruct sequences",
  optimize: "Optimize branch lengths",
  prune: "Prune tree",
  build: "Build tree",
};

export function carriedConfig(target: WebCommand, source: WebCommand, config: SparseConfig): SparseConfig {
  return carryOverConfig(commandSettings(target).settings, commandSettings(source).settings, config);
}

export function commandSwitchNote(requested: WebCommand, loaded: WebCommand): string | undefined {
  return requested === loaded ? undefined : `Switched to ${commandSettings(loaded).title}`;
}
