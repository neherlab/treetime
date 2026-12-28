import { type JsonValue, type SettingOption, zShareGroupSetting } from "@neherlab/app-contracts";
import { isJsonObject, isString } from "@neherlab/app-ui/settings/json";

export const DEFAULT_SHARING = "#default";

export const GIVEN_GROUPS = "#groups";

export const EVERY_PARTITION = "#every";

export const OTHER_VALUE = "#other";

export function sharingMode(value: JsonValue | undefined, options: readonly SettingOption[]): string {
  if (!Array.isArray(value) || value.length === 0) {
    return DEFAULT_SHARING;
  }

  const [first] = value;

  if (value.length === 1) {
    const standalone = options.find((option) => option.value === first);

    if (standalone !== undefined) {
      return standalone.value;
    }

    if (isParamList(first)) {
      return EVERY_PARTITION;
    }
  }

  return value.every(isJsonObject) ? GIVEN_GROUPS : OTHER_VALUE;
}

export function sharingValue(mode: string, params: readonly string[]): JsonValue {
  if (mode === DEFAULT_SHARING) {
    return [];
  }

  if (mode === EVERY_PARTITION) {
    return paramsValue(params);
  }

  return mode === GIVEN_GROUPS ? [{}] : [mode];
}

export function sharedParams(value: JsonValue | undefined): string[] {
  const [first] = Array.isArray(value) ? value : [];

  return isParamList(first) ? first.split(",").map((param) => param.trim()) : [];
}

export function paramsValue(params: readonly string[]): JsonValue {
  return [params.join(",")];
}

function isParamList(entry: JsonValue | undefined): entry is string {
  // oxlint-disable-next-line custom/no-contract-parse -- the form holds the setting as untyped JSON, which the user edits
  return isString(entry) && zShareGroupSetting.safeParse(entry).success;
}
