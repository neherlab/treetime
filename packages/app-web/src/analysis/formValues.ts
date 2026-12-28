import type { JsonValue, SparseConfig } from "@neherlab/app-contracts";
import { isJsonObject } from "@neherlab/app-ui/settings/json";
import type { DeepPartialSkipArrayKey } from "react-hook-form";

type FormScalar = string | number | boolean;

type FormField = FormScalar | FormScalar[];

type FormRecord = { [field: string]: FormField };

type FormBlocks = FormField | FormScalar[][];

type FormRule = { [field: string]: FormBlocks };

type FormItemMap = { [field: string]: FormBlocks | FormRule[] };

type FormItem = FormScalar | FormItemMap;

type FormMap = { [field: string]: FormField | FormMap };

type PartialJson = FormScalar | PartialJson[] | PartialMap;

type PartialMap = { [key: string]: PartialJson | undefined };

export type FormValue = FormField | FormRecord[] | FormItem[] | FormMap;

export type FormConfig = { [key: string]: FormValue | undefined };

export function toFormConfig(config: SparseConfig): FormConfig {
  return Object.fromEntries(Object.entries(config).map(([key, value]) => [key, formValue(value)]));
}

export function toFormValue(value: JsonValue | undefined): FormValue | undefined {
  return value === undefined ? undefined : formValue(value);
}

export function fromFormConfig(values: DeepPartialSkipArrayKey<FormConfig>): SparseConfig {
  return definedEntries(values, configValue);
}

function configValue(value: PartialJson): JsonValue {
  if (Array.isArray(value)) {
    return value.map(configValue);
  }

  return isPartialMap(value) ? definedEntries(value, configValue) : value;
}

function definedEntries<T>(values: { [key: string]: T | undefined }, convert: (value: T) => JsonValue): SparseConfig {
  return Object.fromEntries(
    Object.entries(values).flatMap(([key, value]) => (value === undefined ? [] : [[key, convert(value)]])),
  );
}

function formValue(value: JsonValue): FormValue {
  if (isFormField(value)) {
    return value;
  }

  if (Array.isArray(value) && value.every(isFormItem)) {
    return value;
  }

  if (isFormMap(value)) {
    return value;
  }

  throw new Error(`The settings form cannot hold the value ${JSON.stringify(value)}`);
}

function isFormItem(value: JsonValue): value is FormItem {
  return isFormScalar(value) || (isJsonObject(value) && Object.values(value).every(isItemField));
}

function isFormMap(value: JsonValue): value is FormMap {
  return isJsonObject(value) && Object.values(value).every((field) => isFormField(field) || isFormMap(field));
}

function isItemField(value: JsonValue): value is FormBlocks | FormRule[] {
  return isFormBlocks(value) || (Array.isArray(value) && value.every(isFormRule));
}

function isFormRule(value: JsonValue): value is FormRule {
  return isJsonObject(value) && Object.values(value).every(isFormBlocks);
}

function isFormBlocks(value: JsonValue): value is FormBlocks {
  return isFormField(value) || (Array.isArray(value) && value.every(isScalarList));
}

function isFormField(value: JsonValue): value is FormField {
  return isFormScalar(value) || isScalarList(value);
}

function isScalarList(value: JsonValue): value is FormScalar[] {
  return Array.isArray(value) && value.every(isFormScalar);
}

function isPartialMap(value: PartialJson): value is PartialMap {
  return typeof value === "object" && !Array.isArray(value);
}

function isFormScalar(value: JsonValue): value is FormScalar {
  return !Array.isArray(value) && !isJsonObject(value);
}
