import {
  type AlignmentItem,
  type AlignmentItemMap,
  type JsonValue,
  type SparseConfig,
  zAlignmentItemMap,
} from "@neherlab/app-contracts";
import type { z } from "zod";

import { isJsonObject, isString } from "./json";

export const ALIGNMENT_SETTING = "alignment";

export const ANNOTATION_SLOT = "annotation";

const VALUE_ISSUES: ReadonlySet<string> = new Set(["too_small", "too_big", "invalid_format", "not_multiple_of"]);

const FIELD_PROBLEMS = new Map([
  ["name", "A name starts with a letter or digit and has up to 64 letters, digits, '.', '_' or '-'"],
  ["reading_frame", "The reading frame is 1, 2 or 3"],
  ["partitions", "Add one or more rules"],
  ["partitions.name", "A rule name has one or more characters and no '/'"],
  ["partitions.cds", "Select one or more CDSs"],
  ["partitions.peptides", "Select one or more peptides"],
  ["partitions.codon_positions", "Select one or more codon positions"],
  ["partitions.sites", "A site range is a site, a range such as 1-300, or a range with a step such as 301-900\\3"],
  ["partitions.gamma_categories", "Gamma rate categories are a whole number of 1 or more"],
]);

export function itemForm(item: JsonValue): ItemForm | undefined {
  if (isString(item)) {
    return { map: { path: item }, problems: [] };
  }

  // oxlint-disable-next-line custom/no-contract-parse -- the form holds the setting as untyped JSON, which the user edits
  const parsed = zAlignmentItemMap.safeParse(item);
  const problems = parsed.success ? [] : valueProblems(parsed.error.issues, []);

  if (problems === undefined) {
    return undefined;
  }

  return isEditableItem(item) ? { map: item, problems } : undefined;
}

export function itemProblems(problems: readonly FieldProblem[]): string[] {
  return problemTexts(problems.filter((problem) => ruleOf(problem) === undefined));
}

export function ruleProblems(problems: readonly FieldProblem[], rule: number): string[] {
  return problemTexts(problems.filter((problem) => ruleOf(problem) === rule));
}

export function hasFieldProblem(problems: readonly FieldProblem[], path: readonly PropertyKey[]): boolean {
  return problems.some((problem) => path.every((key, position) => problem.path[position] === key));
}

export function itemValue(map: AlignmentItemMap): AlignmentItem {
  return Object.keys(map).length === 1 ? map.path : map;
}

export function settingItems(value: JsonValue | undefined): JsonValue[] {
  return Array.isArray(value) ? value : [];
}

export function withItem(value: JsonValue | undefined, index: number, item: AlignmentItem): JsonValue[] {
  return settingItems(value).map((current, position) => (position === index ? item : current));
}

export function itemPaths(item: JsonValue, field: ItemPathField): string[] {
  if (isString(item)) {
    return field === "path" && item !== "" ? [item] : [];
  }

  const path = isJsonObject(item) ? item[field] : undefined;

  return isString(path) && path !== "" ? [path] : [];
}

export function annotationPaths(config: SparseConfig): string[] {
  return settingItems(config[ALIGNMENT_SETTING]).flatMap((item) => itemPaths(item, "annotation"));
}

// oxlint-disable-next-line custom/no-contract-enum-copy -- keys of the alignment item map, which the generated key list happens to share
export type ItemPathField = "path" | "annotation";

// oxlint-disable-next-line custom/no-contract-enum-copy -- keys of the alignment item map, which the generated key list happens to share
export type ItemCoding = Pick<AlignmentItemMap, "annotation" | "reading_frame">;

export interface ItemForm {
  map: AlignmentItemMap;
  problems: FieldProblem[];
}

export interface FieldProblem {
  path: PropertyKey[];
  text: string;
}

function valueProblems(issues: readonly z.core.$ZodIssue[], base: readonly PropertyKey[]): FieldProblem[] | undefined {
  const found = issues.map((issue) => issueProblems(issue, [...base, ...issue.path]));

  return found.every((problems) => problems !== undefined) ? found.flat() : undefined;
}

function issueProblems(issue: z.core.$ZodIssue, path: PropertyKey[]): FieldProblem[] | undefined {
  if (issue.code === "invalid_union") {
    return issue.errors.map((branch) => valueProblems(branch, path)).find((problems) => problems !== undefined);
  }

  const value = VALUE_ISSUES.has(issue.code) || (issue.code === "invalid_type" && issue.expected === "int");

  return value ? [{ path, text: FIELD_PROBLEMS.get(fieldName(path)) ?? issue.message }] : undefined;
}

function fieldName(path: readonly PropertyKey[]): string {
  return path.flatMap((key) => (Number.isInteger(key) ? [] : [String(key)])).join(".");
}

function isEditableItem(item: JsonValue): item is AlignmentItemMap {
  return isJsonObject(item);
}

function ruleOf({ path: [field, rule] }: FieldProblem): number | undefined {
  return field === "partitions" && Number.isInteger(rule) ? Number(rule) : undefined;
}

function problemTexts(problems: readonly FieldProblem[]): string[] {
  return [...new Set(problems.map((problem) => problem.text))];
}
