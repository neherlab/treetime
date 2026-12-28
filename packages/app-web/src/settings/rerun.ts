import type { SparseConfig } from "@neherlab/app-contracts";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import { normalizeConfig } from "@neherlab/app-ui/settings/config";

import type { Run } from "../store/runs";

export function rerunConfig({
  command,
  config,
  changedSettings,
}: Pick<Run, "command" | "config" | "changedSettings">): SparseConfig {
  const specs = commandSettings(command).settings;
  const changed = new Set(changedSettings);
  const kept = new Set(specs.flatMap((spec) => (spec.role === "input" || changed.has(spec.key) ? [spec.key] : [])));

  return normalizeConfig(specs, Object.fromEntries(Object.entries(config).filter(([key]) => kept.has(key))));
}
