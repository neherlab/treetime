import type { CdsFacts, PartitionRule } from "@neherlab/app-contracts";

export const AXIS_CHOICES: readonly AxisOption[] = [
  { choice: "all", label: "All, together" },
  { choice: "each", label: "Each alone" },
  { choice: "rest", label: "The others, together" },
  { choice: "each-rest", label: "Each other one alone" },
  { choice: "together", label: "Selected, together" },
  { choice: "apart", label: "Selected, each alone" },
];

const CODON_POSITIONS = [1, 2, 3] as const;

export function ruleKind(rule: PartitionRule): RuleKind {
  if (rule.cds !== undefined || rule.peptides !== undefined || rule.codon_positions !== undefined) {
    return "coding";
  }

  if (rule.noncoding === true) {
    return "noncoding";
  }

  return rule.sites === undefined ? "fallback" : "sites";
}

export function withKind(rule: PartitionRule, kind: RuleKind): PartitionRule {
  const { cds: _cds, peptides: _peptides, codon_positions: _codon, noncoding: _noncoding, sites, ...kept } = rule;

  if (kind === "coding") {
    return ruleKind(rule) === "coding" ? rule : withSites({ ...kept, cds: "all" }, sites);
  }

  if (kind === "noncoding") {
    return withSites({ ...kept, noncoding: true }, sites);
  }

  return kind === "sites" ? { ...kept, sites: sites ?? [] } : kept;
}

export function axisState<T extends string | number>(value: AxisValue<T> | undefined): AxisState<T> {
  if (value === undefined) {
    return { choice: "all", selected: [], blocks: [] };
  }

  if (!Array.isArray(value)) {
    return { choice: value, selected: [], blocks: [] };
  }

  const nested = value.some((block) => Array.isArray(block));
  const items = value.map((block): T[] => (Array.isArray(block) ? block : [block]));
  const blocks = nested ? items : [items.flat()];
  const selected = blocks.flat();

  return { choice: nested ? "apart" : "together", selected, blocks: selected.length === 0 ? [] : blocks };
}

export function withLabelText(value: AxisValue<string> | undefined, text: string): AxisValue<string> {
  return listValue(listChoice(axisState(value).choice), textBlocks(text));
}

export function withLabelSelection<T extends string | number>(
  value: AxisValue<T> | undefined,
  labels: readonly T[],
): AxisValue<T> {
  const state = axisState(value);
  const choice = listChoice(state.choice);
  const kept = state.blocks.map((block) => block.filter((label) => labels.includes(label))).filter(isFilled);
  const added = labels.filter((label) => !state.selected.includes(label));

  if (choice === "together") {
    return listValue(choice, [[...kept.flat(), ...added]]);
  }

  return listValue(choice, [...kept, ...added.map((label) => [label])]);
}

export function blocksText(blocks: readonly (readonly string[])[]): string {
  return blocks.map((block) => block.join("\n")).join("\n\n");
}

export function textBlocks(text: string): string[][] {
  return text
    .split(/\r?\n[^\S\r\n]*\r?\n/u)
    .map((block) =>
      Array.from(
        new Set(
          block
            .split(/\r?\n/u)
            .map((line) => line.trim())
            .filter((line) => line !== ""),
        ),
      ),
    )
    .filter(isFilled);
}

export function axisValue<T extends string | number>(choice: AxisChoice, selected: readonly T[]): AxisValue<T> {
  if (choice === "together") {
    return [...selected];
  }

  return choice === "apart" ? selected.map((value) => [value]) : choice;
}

export function cdsGroups(cds: readonly CdsFacts[]): GeneGroup[] {
  const groups = Map.groupBy(cds, (entry) => entry.gene);

  return [...groups.entries()].map(([gene, members]) => ({ gene, cds: members }));
}

export function withGroupToggled(selected: readonly string[], group: GeneGroup): string[] {
  const labels = group.cds.map((entry) => entry.label);
  const all = labels.every((label) => selected.includes(label));

  return all ? selected.filter((label) => !labels.includes(label)) : [...new Set([...selected, ...labels])];
}

export function withPeptides(rule: PartitionRule, peptides: AxisValue<string> | undefined): PartitionRule {
  const { peptides: _peptides, ...rest } = rule;

  return peptides === undefined ? rest : { ...rest, cds: rest.cds ?? "all", peptides };
}

export function spacedValues(text: string): string[] {
  return [...new Set(text.split(/\s+/u).filter((value) => value !== ""))];
}

export function codonState(rule: PartitionRule): CodonState {
  const value = rule.codon_positions;

  if (value === undefined || value === "all") {
    return { positions: [...CODON_POSITIONS], blocks: [[...CODON_POSITIONS]], rest: false };
  }

  if (value === "each") {
    return { positions: [...CODON_POSITIONS], blocks: CODON_POSITIONS.map((position) => [position]), rest: false };
  }

  if (!Array.isArray(value)) {
    return { positions: [], blocks: [], rest: true };
  }

  const blocks = value.map((block) => (Array.isArray(block) ? block : [block]));
  const nested = value.some((block) => Array.isArray(block));
  const positions = blocks.flat().toSorted((a, b) => a - b);

  return { positions, blocks: nested ? blocks : [positions], rest: false };
}

export function withCodonPositions(rule: PartitionRule, positions: readonly number[]): PartitionRule {
  const sorted = [...new Set(positions)].toSorted((a, b) => a - b);

  if (sorted.length === CODON_POSITIONS.length && (rule.cds !== undefined || rule.peptides !== undefined)) {
    const { codon_positions: _all, ...rest } = rule;

    return rest;
  }

  return { ...rule, codon_positions: sorted.length === CODON_POSITIONS.length ? "all" : sorted };
}

export function codonBlocksText(state: CodonState): string {
  return state.rest ? "the other positions" : state.blocks.map((block) => block.join("+")).join(" | ");
}

function listChoice(choice: AxisChoice): ListChoice {
  return choice === "apart" ? "apart" : "together";
}

function listValue<T>(choice: ListChoice, blocks: readonly (readonly T[])[]): AxisValue<T> {
  const filled = blocks.filter(isFilled);

  if (choice === "together" && filled.length <= 1) {
    return [...(filled[0] ?? [])];
  }

  return filled.map((block) => block.slice());
}

function isFilled(block: readonly unknown[]): boolean {
  return block.length > 0;
}

type ListChoice = "together" | "apart";

function withSites(rule: PartitionRule, sites: string[] | undefined): PartitionRule {
  return sites === undefined ? rule : { ...rule, sites };
}

export type RuleKind = "coding" | "noncoding" | "sites" | "fallback";

export type AxisValue<T> = "all" | "each" | "rest" | "each-rest" | T[] | T[][];

export type AxisChoice = "all" | "each" | "rest" | "each-rest" | "together" | "apart";

export interface AxisOption {
  choice: AxisChoice;
  label: string;
}

export interface AxisState<T> {
  choice: AxisChoice;
  selected: T[];
  blocks: T[][];
}

export interface GeneGroup {
  gene: string | undefined;
  cds: CdsFacts[];
}

export interface CodonState {
  positions: number[];
  blocks: number[][];
  rest: boolean;
}
