import type { SparseConfig } from "@neherlab/app-contracts";
import type { Locale } from "@neherlab/app-ui/i18n";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import { effectiveValue } from "@neherlab/app-ui/settings/config";
import { defaultText } from "@neherlab/app-ui/settings/help";

import type { Run } from "../store/runs";

export function settingText(run: Run, key: string, locale: Locale): string {
  const config: SparseConfig = run.config;
  const spec = commandSettings(run.command).settings.find((candidate) => candidate.key === key);

  return defaultText(spec === undefined ? config[key] : effectiveValue(config, spec), locale);
}
