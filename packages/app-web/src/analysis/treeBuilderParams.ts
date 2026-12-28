import { zTreeBuilderParams, type JsonValue, type SettingOption, type SparseConfig } from "@neherlab/app-contracts";
import { isJsonObject, isString } from "@neherlab/app-ui/settings/json";

import { withField } from "./nestedValues";

export const TREE_BUILDER_KEY = "tree_builder";

export function offeredMethods(
  options: readonly SettingOption[],
  available: readonly string[] | undefined,
): SettingOption[] {
  return options.filter((option) => available === undefined || available.includes(option.value));
}

export function unavailableMethod(
  available: readonly string[] | undefined,
  current: JsonValue | undefined,
): string | undefined {
  return available !== undefined && isString(current) && !available.includes(current) ? current : undefined;
}

export function methodParams(value: JsonValue | undefined, method: string | undefined): SparseConfig {
  const params = isJsonObject(value) ? value : {};
  const entry = method === undefined ? undefined : params[method];

  return isJsonObject(entry) ? entry : {};
}

export function withMethodField(
  value: JsonValue | undefined,
  method: string,
  key: string,
  next: JsonValue | undefined,
): SparseConfig | undefined {
  const params = isJsonObject(value) ? value : {};

  return withField(params, method, withField(methodParams(value, method), key, next));
}

export function selectedOnly(value: JsonValue | undefined, method: string | undefined): SparseConfig | undefined {
  const entry = isJsonObject(value) && method !== undefined ? value[method] : undefined;

  return method === undefined ? undefined : withField({}, method, entry);
}

export function foreignMethods(value: JsonValue | undefined, selected: string | undefined): string[] {
  return isJsonObject(value) ? Object.keys(value).filter((method) => method !== selected) : [];
}

export function paramsProblems(key: string, value: JsonValue | undefined): ParamsProblem[] {
  // oxlint-disable-next-line custom/no-contract-parse -- the form holds the setting as untyped JSON, which the user edits
  const parsed = value === undefined ? undefined : zTreeBuilderParams.safeParse(value);

  return parsed === undefined || parsed.success
    ? []
    : parsed.error.issues.map((issue) => ({ path: [key, ...issue.path.map(String)].join("."), text: issue.message }));
}

export interface ParamsProblem {
  path: string;
  text: string;
}
