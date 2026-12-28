import type { JsonValue, SparseConfig, VariantSpec } from "@neherlab/app-contracts";
import { withSetting } from "@neherlab/app-ui/settings/json";

export function withField(record: SparseConfig, key: string, value: JsonValue | undefined): SparseConfig | undefined {
  const next = withSetting(record, key, value);

  return Object.keys(next).length === 0 ? undefined : next;
}

export function switchVariant(record: SparseConfig, tag: string, variant: VariantSpec): SparseConfig {
  const kept = variant.fields.flatMap((field) => {
    const value = record[field.key];

    return value === undefined ? [] : [[field.key, value] as const];
  });

  return { [tag]: variant.value, ...Object.fromEntries(kept) };
}
