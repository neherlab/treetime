import {
  type AnnotationFacts,
  type AppCommand,
  type CdsFacts,
  type GtrModelName,
  type PartitionRule,
  type PartitionRules,
  zGtrModelName,
} from "@neherlab/app-contracts";
import { Button } from "@neherlab/design/ui/button";
import { Input } from "@neherlab/design/ui/input";
import { NativeSelect, NativeSelectOption } from "@neherlab/design/ui/native-select";
import { ToggleGroup, ToggleGroupItem } from "@neherlab/design/ui/toggle-group";
import { Tooltip, TooltipContent, TooltipTrigger } from "@neherlab/design/ui/tooltip";
import { cn } from "cn";
import { useCallback, useContext, useMemo } from "react";
import { ListBoxItem, type Selection } from "react-aria-components";
import Plus from "~icons/lucide/plus";
import RotateCcw from "~icons/lucide/rotate-ccw";
import Trash from "~icons/lucide/trash-2";

import { type FieldProblem, hasFieldProblem, type ItemCoding, ruleProblems } from "../settings/alignmentItems";
import { commandSettings } from "../settings/catalog";
import { isNumber } from "../settings/json";
import { ruleList } from "../settings/partitionModes";
import {
  AXIS_CHOICES,
  type AxisValue,
  axisState,
  axisValue,
  codonBlocksText,
  codonState,
  type RuleKind,
  ruleKind,
  withCodonPositions,
  withKind,
  withLabelSelection,
  withLabelText,
  withPeptides,
} from "../settings/partitionRules";
import { CdsPicker } from "./CdsPicker";
import { LabelListBox, LabelPopover } from "./LabelPopover";
import { ListTextInput } from "./ListTextInput";
import { NumberInput } from "./NumberInput";
import { PartitionViewContext, ruleStatus } from "./partitionView";

const RULE_KINDS: readonly { kind: RuleKind; label: string }[] = [
  { kind: "coding", label: "Coding sites" },
  { kind: "noncoding", label: "Non-coding sites" },
  { kind: "sites", label: "Site ranges" },
  { kind: "fallback", label: "Remaining sites" },
];

const CODON_TOGGLES = ["1", "2", "3"] as const;

const RUN_MODEL = "";

const NO_SITES: readonly string[] = [];

const NO_CDS: readonly CdsFacts[] = [];

const NO_PARAMS: readonly string[] = [];

export function PartitionRulesEditor({
  command,
  number,
  rules,
  problems,
  coding,
  annotation,
  setRules,
}: {
  command: AppCommand;
  number: number | undefined;
  rules: PartitionRules | undefined;
  problems: readonly FieldProblem[];
  coding: ItemCoding;
  annotation: AnnotationFacts | undefined;
  setRules: (rules: PartitionRules | undefined) => void;
}) {
  const list = useMemo(() => ruleList(rules, coding), [coding, rules]);

  const setRule = useCallback(
    (index: number, rule: PartitionRule) =>
      setRules(list.map((current, position) => (position === index ? rule : current))),
    [list, setRules],
  );

  const removeRule = useCallback(
    (index: number) => {
      const next = list.filter((_, position) => position !== index);

      setRules(next.length === 0 ? undefined : next);
    },
    [list, setRules],
  );

  const addRule = useCallback(
    () => setRules([...list, coding.annotation === undefined ? { sites: [] } : { cds: "rest" }]),
    [coding.annotation, list, setRules],
  );

  return (
    <div className="grid gap-2">
      <ol aria-label="Partition rules" className="grid gap-2">
        {list.map((rule, index) => (
          <RuleRow
            // oxlint-disable-next-line react/no-array-index-key -- a rule has no identity but its number, which the preview and the messages name
            key={index}
            command={command}
            number={number}
            index={index}
            rule={rule}
            problems={problems}
            annotation={annotation}
            coded={coding.annotation !== undefined || coding.reading_frame !== undefined}
            annotated={coding.annotation !== undefined}
            setRule={setRule}
            removeRule={removeRule}
          />
        ))}
      </ol>
      <Button type="button" variant="outline" size="sm" onClick={addRule} className="self-start">
        <Plus aria-hidden />
        Add rule
      </Button>
    </div>
  );
}

function RuleRow({
  command,
  number,
  index,
  rule,
  problems,
  annotation,
  coded,
  annotated,
  setRule,
  removeRule,
}: {
  command: AppCommand;
  number: number | undefined;
  index: number;
  rule: PartitionRule;
  problems: readonly FieldProblem[];
  annotation: AnnotationFacts | undefined;
  coded: boolean;
  annotated: boolean;
  setRule: (index: number, rule: PartitionRule) => void;
  removeRule: (index: number) => void;
}) {
  const kind = ruleKind(rule);
  const label = `rule ${index + 1}`;
  const fieldProblems = ruleProblems(problems, index);
  const update = useCallback((next: PartitionRule) => setRule(index, next), [index, setRule]);
  const onRemove = useCallback(() => removeRule(index), [index, removeRule]);

  const onKind = useCallback(
    (event: React.ChangeEvent<HTMLSelectElement>) => {
      const next = RULE_KINDS.find((option) => option.kind === event.target.value)?.kind ?? "fallback";

      update(withKind(rule, next));
    },
    [rule, update],
  );

  const onName = useCallback(
    (event: React.ChangeEvent<HTMLInputElement>) => {
      const { name: _name, ...rest } = rule;
      const name = event.target.value;

      update(name === "" ? rest : { ...rest, name });
    },
    [rule, update],
  );

  return (
    <li className="grid gap-2 rounded-md border p-2">
      <div className="flex flex-wrap items-center gap-2">
        <span className="text-muted-foreground font-mono text-xs tabular-nums">{index + 1}</span>
        <NativeSelect size="sm" aria-label={`Kind of ${label}`} value={kind} onChange={onKind}>
          {RULE_KINDS.map((option) => (
            <NativeSelectOption
              key={option.kind}
              value={option.kind}
              disabled={!coded && (option.kind === "coding" || option.kind === "noncoding")}
            >
              {option.label}
            </NativeSelectOption>
          ))}
        </NativeSelect>
        <Input
          type="text"
          aria-label={`Name of ${label}`}
          placeholder="Name"
          value={rule.name ?? ""}
          onChange={onName}
          aria-invalid={hasFieldProblem(problems, ["partitions", index, "name"])}
          className="h-7 w-32 font-mono text-xs"
        />
        <ModelControls command={command} label={label} rule={rule} update={update} />
        <Tooltip>
          <TooltipTrigger
            render={
              <Button
                type="button"
                variant="ghost"
                size="icon-sm"
                aria-label={`Remove ${label}`}
                onClick={onRemove}
                className="ml-auto"
              >
                <Trash aria-hidden />
              </Button>
            }
          />
          <TooltipContent>Remove this rule</TooltipContent>
        </Tooltip>
      </div>
      {kind === "coding" && (
        <CodingControls
          label={label}
          rule={rule}
          cdsInvalid={hasFieldProblem(problems, ["partitions", index, "cds"])}
          peptidesInvalid={hasFieldProblem(problems, ["partitions", index, "peptides"])}
          annotated={annotated}
          annotation={annotation}
          update={update}
        />
      )}
      {kind !== "fallback" && <SitesControl label={label} rule={rule} update={update} />}
      {fieldProblems.map((problem) => (
        <span key={problem} className="text-destructive text-xs">
          {problem}
        </span>
      ))}
      {number !== undefined && fieldProblems.length === 0 && <RuleStatusLine number={number} rule={index + 1} />}
    </li>
  );
}

function CodingControls({
  label,
  rule,
  cdsInvalid,
  peptidesInvalid,
  annotated,
  annotation,
  update,
}: {
  label: string;
  rule: PartitionRule;
  cdsInvalid: boolean;
  peptidesInvalid: boolean;
  annotated: boolean;
  annotation: AnnotationFacts | undefined;
  update: (rule: PartitionRule) => void;
}) {
  const cds = axisState(rule.cds);
  const selected = useMemo(() => new Set(cds.selected), [cds.selected]);

  const peptideLabels = useMemo(
    () => [
      ...new Set(
        (annotation?.cds ?? [])
          .filter((entry) => (cds.choice !== "together" && cds.choice !== "apart" ? true : selected.has(entry.label)))
          .flatMap((entry) => entry.peptides),
      ),
    ],
    [annotation, cds.choice, selected],
  );

  const setCds = useCallback((value: AxisValue<string>) => update({ ...rule, cds: value }), [rule, update]);

  const setPeptides = useCallback(
    (value: AxisValue<string> | undefined) => update(withPeptides(rule, value)),
    [rule, update],
  );

  return (
    <div className="flex flex-wrap items-center gap-2">
      {annotated ? (
        <CdsPicker
          label={`CDSs of ${label}`}
          value={rule.cds}
          cds={annotation?.cds ?? NO_CDS}
          invalid={cdsInvalid}
          onChange={setCds}
        />
      ) : (
        <span className="text-muted-foreground text-xs">Every CDS of the reading frame</span>
      )}
      {annotated && annotation === undefined && (
        <span className="text-muted-foreground text-xs">CDS labels appear when the annotation is read</span>
      )}
      {peptideLabels.length > 0 && (
        <PeptideControl
          label={`Peptides of ${label}`}
          rule={rule}
          peptides={peptideLabels}
          invalid={peptidesInvalid}
          onChange={setPeptides}
        />
      )}
      <CodonControl label={label} rule={rule} update={update} />
    </div>
  );
}

function PeptideControl({
  label,
  rule,
  peptides,
  invalid,
  onChange,
}: {
  label: string;
  rule: PartitionRule;
  peptides: readonly string[];
  invalid: boolean;
  onChange: (value: AxisValue<string> | undefined) => void;
}) {
  const state = axisState(rule.peptides);
  const selectedKeys = useMemo(() => new Set(state.selected), [state.selected]);

  const onChoice = useCallback(
    (event: React.ChangeEvent<HTMLSelectElement>) => {
      const choice = AXIS_CHOICES.find((option) => option.choice === event.target.value)?.choice ?? "all";

      onChange(
        choice === "all" ? undefined : axisValue(choice, state.selected.length === 0 ? peptides : state.selected),
      );
    },
    [onChange, peptides, state.selected],
  );

  const onText = useCallback((text: string) => onChange(withLabelText(rule.peptides, text)), [onChange, rule.peptides]);

  const onSelection = useCallback(
    (keys: Selection) => {
      const labels = [...state.selected, ...peptides];

      onChange(withLabelSelection(rule.peptides, keys === "all" ? labels : labels.filter((key) => keys.has(key))));
    },
    [onChange, peptides, rule.peptides, state.selected],
  );

  return (
    <div className="flex items-center gap-1">
      <NativeSelect size="sm" aria-label={label} value={state.choice} onChange={onChoice} aria-invalid={invalid}>
        {AXIS_CHOICES.map((option) => (
          <NativeSelectOption key={option.choice} value={option.choice}>
            {option.choice === "all" ? "Peptides: no split" : `Peptides: ${option.label.toLowerCase()}`}
          </NativeSelectOption>
        ))}
      </NativeSelect>
      {(state.choice === "together" || state.choice === "apart") && (
        <LabelPopover label={label} noun="Peptide" blocks={state.blocks} invalid={invalid} onText={onText}>
          <LabelListBox label={label} selectedKeys={selectedKeys} onSelectionChange={onSelection}>
            {peptides.map((peptide) => (
              <ListBoxItem
                key={peptide}
                id={peptide}
                textValue={peptide}
                className="data-focus-visible:ring-ring/50 data-hovered:bg-accent data-selected:bg-selected flex cursor-pointer items-center rounded-sm px-2 py-1 font-mono text-sm outline-none data-focus-visible:ring-2"
              >
                {peptide}
              </ListBoxItem>
            ))}
          </LabelListBox>
        </LabelPopover>
      )}
    </div>
  );
}

function CodonControl({
  label,
  rule,
  update,
}: {
  label: string;
  rule: PartitionRule;
  update: (rule: PartitionRule) => void;
}) {
  const state = codonState(rule);
  const pressed = useMemo(() => state.positions.map(String), [state.positions]);

  const onToggle = useCallback(
    (next: string[]) => {
      if (next.length > 0) {
        update(withCodonPositions(rule, next.map(Number)));
      }
    },
    [rule, update],
  );

  const onEach = useCallback(() => update({ ...rule, codon_positions: "each" }), [rule, update]);
  const onSplit = useCallback(() => update({ ...rule, codon_positions: [[1, 2], [3]] }), [rule, update]);

  return (
    <div className="flex items-center gap-1">
      <ToggleGroup
        aria-label={`Codon positions of ${label}`}
        multiple
        variant="outline"
        size="sm"
        spacing={0}
        value={pressed}
        onValueChange={onToggle}
      >
        {CODON_TOGGLES.map((position) => (
          <ToggleGroupItem key={position} value={position} className="h-7 w-7 font-mono text-xs">
            {position}
          </ToggleGroupItem>
        ))}
      </ToggleGroup>
      <Button
        type="button"
        variant="ghost"
        size="sm"
        onClick={onEach}
        aria-label={`Each codon position alone in ${label}`}
      >
        1 | 2 | 3
      </Button>
      <Button
        type="button"
        variant="ghost"
        size="sm"
        onClick={onSplit}
        aria-label={`Positions 1 and 2 together, 3 alone in ${label}`}
      >
        1+2 | 3
      </Button>
      <span className="text-muted-foreground font-mono text-xs">{codonBlocksText(state)}</span>
    </div>
  );
}

function SitesControl({
  label,
  rule,
  update,
}: {
  label: string;
  rule: PartitionRule;
  update: (rule: PartitionRule) => void;
}) {
  const onChange = useCallback(
    (sites: string[]) => {
      const { sites: _sites, ...rest } = rule;

      update(sites.length === 0 && ruleKind(rule) !== "sites" ? rest : { ...rest, sites });
    },
    [rule, update],
  );

  return (
    <ListTextInput
      aria-label={`Site ranges of ${label}`}
      placeholder={
        ruleKind(rule) === "sites" ? "Site ranges, for example 1-300 301-900\\3" : "Only these site ranges (optional)"
      }
      values={rule.sites ?? NO_SITES}
      onValuesChange={onChange}
      className="h-7 font-mono text-xs"
    />
  );
}

function ModelControls({
  command,
  label,
  rule,
  update,
}: {
  command: AppCommand;
  label: string;
  rule: PartitionRule;
  update: (rule: PartitionRule) => void;
}) {
  const models = commandSettings(command).settings.find((spec) => spec.key === "model")?.options ?? [];

  const onModel = useCallback(
    (event: React.ChangeEvent<HTMLSelectElement>) => {
      const { model: _model, ...rest } = rule;
      const model = modelName(event.target.value);

      update(model === undefined ? rest : { ...rest, model });
    },
    [rule, update],
  );

  const onParams = useCallback((params: string[]) => update({ ...rule, model_params: params }), [rule, update]);

  const onInherit = useCallback(() => {
    const { model_params: _params, ...rest } = rule;

    update(rest);
  }, [rule, update]);

  const onGamma = useCallback(
    (next: number | string | undefined) => {
      const { gamma_categories: _gamma, ...rest } = rule;

      update(isNumber(next) && Number.isInteger(next) && next >= 1 ? { ...rest, gamma_categories: next } : rest);
    },
    [rule, update],
  );

  return (
    <div className="flex items-center gap-1">
      <NativeSelect size="sm" aria-label={`Model of ${label}`} value={rule.model ?? RUN_MODEL} onChange={onModel}>
        <NativeSelectOption value={RUN_MODEL}>Run model</NativeSelectOption>
        {models.map((option) => (
          <NativeSelectOption key={option.value} value={option.value} title={option.help}>
            {option.value}
          </NativeSelectOption>
        ))}
      </NativeSelect>
      <NumberInput
        aria-label={`Gamma rate categories of ${label}`}
        placeholder="Run gamma"
        value={rule.gamma_categories}
        onValueChange={onGamma}
        className="h-7 w-24 font-mono text-xs"
      />
      <ListTextInput
        aria-label={`Model parameters of ${label}`}
        placeholder={rule.model_params === undefined ? "Run model parameters" : "No model parameters"}
        values={rule.model_params ?? NO_PARAMS}
        onValuesChange={onParams}
        className="h-7 w-40 font-mono text-xs"
      />
      {rule.model_params !== undefined && (
        <Tooltip>
          <TooltipTrigger
            render={
              <Button
                type="button"
                variant="ghost"
                size="icon-sm"
                aria-label={`Use the model parameters of the run in ${label}`}
                onClick={onInherit}
              >
                <RotateCcw aria-hidden />
              </Button>
            }
          />
          <TooltipContent>Use the model parameters of the run</TooltipContent>
        </Tooltip>
      )}
    </div>
  );
}

function RuleStatusLine({ number, rule }: { number: number; rule: number }) {
  const view = useContext(PartitionViewContext);
  const status = ruleStatus(view.fresh ? view.preview : undefined, number, rule);

  if (!view.fresh) {
    return <span className="text-muted-foreground text-xs">{view.failed ? "Not checked" : "Checking..."}</span>;
  }

  return (
    <span className={cn("text-xs", status.error === undefined ? "text-muted-foreground" : "text-destructive")}>
      {status.error ??
        `${status.partitions} ${status.partitions === 1 ? "partition" : "partitions"}, ${status.sites.toLocaleString("en-US")} sites`}
    </span>
  );
}

function modelName(value: string): GtrModelName | undefined {
  // oxlint-disable-next-line custom/no-contract-parse -- the value comes from a select element
  const parsed = zGtrModelName.safeParse(value);

  return parsed.success ? parsed.data : undefined;
}
