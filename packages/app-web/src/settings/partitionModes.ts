import type { AlignmentItemMap, JsonValue, PartitionRule, PartitionRules, SparseConfig } from "@neherlab/app-contracts";
import { sameJson } from "@neherlab/app-ui/settings/json";

import { type ItemCoding, itemPaths, settingItems } from "./alignmentItems";

export const PARTITION_MODES: readonly ModeOption[] = [
  { mode: "whole", label: "Whole file", coding: "none" },
  { mode: "cds", label: "Per CDS", coding: "annotation" },
  { mode: "codon-positions", label: "Codon positions", coding: "any" },
  { mode: "codon-12-3", label: "Codon 1+2 / 3", coding: "any" },
  { mode: "cds-codon", label: "Per CDS and position", coding: "annotation" },
  { mode: "custom", label: "Custom", coding: "none" },
];

const MODE_RULES: Readonly<Record<PresetMode, PartitionRules>> = {
  cds: "cds",
  "codon-positions": "codon-positions",
  "codon-12-3": [{ codon_positions: [[1, 2], [3]] }],
  "cds-codon": [{ cds: "each", codon_positions: "each" }],
};

const PRESET_MODES: readonly PresetMode[] = ["cds", "codon-positions", "codon-12-3", "cds-codon"];

export function itemMode(item: AlignmentItemMap): PartitionMode {
  const { partitions } = item;

  if (partitions === undefined) {
    return "whole";
  }

  return PRESET_MODES.find((mode) => sameJson(MODE_RULES[mode], partitions)) ?? "custom";
}

export function shownMode(item: AlignmentItemMap, customPicked: boolean): PartitionMode {
  return customPicked && item.partitions !== undefined ? "custom" : itemMode(item);
}

export function modeItem({ item, mode, kept, annotationRead }: ModeChange): AlignmentItemMap {
  const { path, name, partitions } = item;
  const coding = keptCoding(item, kept);
  const base: AlignmentItemMap = name === undefined ? { path } : { path, name };

  if (mode === "whole") {
    return annotationRead && coding.annotation !== undefined ? { ...base, annotation: coding.annotation } : base;
  }

  const rules = mode === "custom" ? ruleList(partitions, coding) : MODE_RULES[mode];

  return { ...base, ...coding, partitions: rules };
}

export function codingItem(item: AlignmentItemMap, coding: ItemCoding, annotationRead: boolean): AlignmentItemMap {
  const { annotation: _annotation, reading_frame: _frame, ...rest } = item;
  const mode = itemMode(item);
  const option = PARTITION_MODES.find((candidate) => candidate.mode === mode);
  const kept = option === undefined || modeAvailable(option, coding) || mode === "custom" ? mode : "whole";

  return modeItem({ item: rest, mode: kept, kept: coding, annotationRead });
}

export function itemKeys(settingKey: string, value: JsonValue | undefined): string[] {
  const paths = settingItems(value).map((item) => itemPaths(item, "path").join(""));

  return paths.map(
    (path, index) => `${settingKey}\n${path}\n${paths.slice(0, index).filter((other) => other === path).length + 1}`,
  );
}

export function parkedAnnotationPaths(config: SparseConfig, parked: ParkedCodings): string[] {
  return Object.entries(config)
    .flatMap(([settingKey, value]) => itemKeys(settingKey, value))
    .flatMap((key) => {
      const annotation = parked[key]?.annotation;

      return annotation === undefined ? [] : [annotation];
    });
}

export function keptCoding(item: AlignmentItemMap, kept: ItemCoding): ItemCoding {
  return codingOf({
    annotation: item.annotation ?? kept.annotation,
    reading_frame: item.reading_frame ?? kept.reading_frame,
  });
}

export function modeAvailable(option: ModeOption, coding: ItemCoding): boolean {
  if (option.coding === "annotation") {
    return coding.annotation !== undefined;
  }

  return option.coding === "none" || coding.annotation !== undefined || coding.reading_frame !== undefined;
}

export function ruleList(partitions: PartitionRules | undefined, coding: ItemCoding): PartitionRule[] {
  if (Array.isArray(partitions)) {
    return partitions;
  }

  if (partitions === "cds") {
    return [{ cds: "each" }];
  }

  if (partitions === "codon-positions") {
    return [{ codon_positions: "each" }];
  }

  if (coding.annotation !== undefined) {
    return [{ cds: "each" }];
  }

  return coding.reading_frame === undefined ? [{ sites: [] }, {}] : [{ codon_positions: "each" }];
}

export type PartitionMode = "whole" | PresetMode | "custom";

export type ParkedCodings = Readonly<Record<string, ItemCoding>>;

export interface ModeOption {
  mode: PartitionMode;
  label: string;
  coding: "none" | "annotation" | "any";
}

export interface ModeChange {
  item: AlignmentItemMap;
  mode: PartitionMode;
  kept: ItemCoding;
  annotationRead: boolean;
}

type PresetMode = "cds" | "codon-positions" | "codon-12-3" | "cds-codon";

function codingOf({ annotation, reading_frame }: CodingCandidates): ItemCoding {
  if (annotation !== undefined) {
    return { annotation };
  }

  return reading_frame === undefined ? {} : { reading_frame };
}

interface CodingCandidates {
  annotation: string | undefined;
  reading_frame: number | undefined;
}
