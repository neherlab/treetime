import type { RunRecord, SparseConfig } from "@neherlab/app-contracts";
import type { Locale } from "@neherlab/app-ui/i18n";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import { effectiveValue } from "@neherlab/app-ui/settings/config";
import { defaultText } from "@neherlab/app-ui/settings/help";

export function settingText(record: RunRecord, key: string, locale: Locale): string {
  const config: SparseConfig = record.config;
  const spec = commandSettings(record.command).settings.find((candidate) => candidate.key === key);

  return defaultText(spec === undefined ? config[key] : effectiveValue(config, spec), locale);
}
