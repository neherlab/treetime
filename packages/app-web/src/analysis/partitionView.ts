import {
  type AlignmentPartitions,
  errorMessage,
  type InputFacts,
  type JsonValue,
  type PartitionError,
  type PartitionFacts,
  type PartitionPreview,
  type SparseConfig,
} from "@neherlab/app-contracts";
import { isString, sameJson } from "@neherlab/app-ui/settings/json";
import { DATA_COLORS } from "@neherlab/design/tokens";
import { createContext } from "react";

export const PartitionViewContext = createContext<PartitionView>({
  facts: undefined,
  preview: undefined,
  fresh: false,
  failed: false,
  annotationRead: false,
});

export function previewFresh({ checked, current, checkPending, factsPending }: PreviewRequest): boolean {
  return !checkPending && !factsPending && checked !== undefined && sameJson(checked, current);
}

export function checkFailures({ factsError, checkError }: CheckErrors): string[] {
  return [
    ...(factsError === null ? [] : [`The input files cannot be checked: ${errorMessage(factsError)}`]),
    ...(checkError === null ? [] : [`The settings cannot be checked: ${errorMessage(checkError)}`]),
  ];
}

export function annotationRead(config: SparseConfig): boolean {
  const translations: JsonValue | undefined = config["translations"];

  return isString(translations) && translations !== "";
}

export function itemPartitions(preview: PartitionPreview | undefined, number: number): AlignmentPartitions | undefined {
  return preview?.alignments.find((alignment) => alignment.alignment === number);
}

export function itemError(preview: PartitionPreview | undefined, number: number): PartitionError | undefined {
  const error = preview?.error;

  return error !== undefined && (error.alignment === undefined || error.alignment === number) ? error : undefined;
}

export function ruleStatus(preview: PartitionPreview | undefined, number: number, rule: number): RuleStatus {
  const error = itemError(preview, number);
  const partitions = (itemPartitions(preview, number)?.partitions ?? []).filter((partition) => partition.rule === rule);

  return {
    error: error?.rule === rule ? error.message : undefined,
    partitions: partitions.length,
    sites: partitions.reduce((total, partition) => total + partition.sites, 0),
  };
}

export function partitionColor(index: number): string {
  const color = DATA_COLORS[index % DATA_COLORS.length] ?? "data-gray";

  return `var(--${color})`;
}

export function laneRects(partition: PartitionFacts): LaneRect[] {
  return partition.runs.map((run) => {
    const x = run.start - 1;
    const step = Math.max(run.step, 1);

    return { x, width: run.end - run.start + 1, step, phase: x % step };
  });
}

export function lanePatterns(rects: readonly LaneRect[]): LanePattern[] {
  const patterns = rects.flatMap(({ step, phase }) =>
    step > 1 ? [[patternId({ step, phase }), { id: patternId({ step, phase }), step, phase }] as const] : [],
  );

  return [...new Map(patterns).values()];
}

export function patternId({ step, phase }: Pick<LaneRect, "step" | "phase">): string {
  return `${step}-${phase}`;
}

export interface PartitionView {
  facts: InputFacts | undefined;
  preview: PartitionPreview | undefined;
  fresh: boolean;
  failed: boolean;
  annotationRead: boolean;
}

export interface PreviewRequest {
  checked: SparseConfig | undefined;
  current: SparseConfig;
  checkPending: boolean;
  factsPending: boolean;
}

export interface CheckErrors {
  factsError: Error | null;
  checkError: Error | null;
}

export interface RuleStatus {
  error: string | undefined;
  partitions: number;
  sites: number;
}

export interface LaneRect {
  x: number;
  width: number;
  step: number;
  phase: number;
}

export interface LanePattern {
  id: string;
  step: number;
  phase: number;
}
