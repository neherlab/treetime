import type { AlignmentFacts, AlignmentItemMap, WebCommand, JsonValue } from "@neherlab/app-contracts";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import { Button } from "@neherlab/design/ui/button";
import { Input } from "@neherlab/design/ui/input";
import { NativeSelect, NativeSelectOption } from "@neherlab/design/ui/native-select";
import { Tooltip, TooltipContent, TooltipTrigger } from "@neherlab/design/ui/tooltip";
import { useCallback, useContext, useMemo, useState } from "react";
import { useController, useFormContext, useWatch } from "react-hook-form";
import FileUp from "~icons/lucide/file-up";
import X from "~icons/lucide/x";

import {
  ALIGNMENT_SETTING,
  type FieldProblem,
  hasFieldProblem,
  type ItemCoding,
  itemForm,
  itemProblems,
  itemValue,
  settingItems,
  withItem,
} from "../settings/alignmentItems";
import { annotationFactsText, baseName, slotProblems } from "../settings/inputs";
import {
  codingItem,
  itemKeys,
  keptCoding,
  modeAvailable,
  modeItem,
  PARTITION_MODES,
  type PartitionMode,
  shownMode,
} from "../settings/partitionModes";
import { useDraftStore } from "../store/draft";
import { releasedUploads } from "./fileSelection";
import { toFormValue, type FormConfig } from "./formValues";
import { PartitionPreviewView } from "./PartitionPreviewView";
import { PartitionRulesEditor } from "./PartitionRulesEditor";
import { PartitionViewContext } from "./partitionView";
import { useAnnotationDrop } from "./useAnnotationDrop";
import { useRunUploads } from "./useRunUploads";

const NO_CODING: ItemCoding = {};

const READING_FRAMES = [1, 2, 3] as const;

const NAME_PATH = ["name"];

export function AlignmentItemsEditor({ command, settingKey }: { command: WebCommand; settingKey: string }) {
  const { field } = useController<FormConfig>({ name: settingKey });
  const { getValues } = useFormContext<FormConfig>();
  const value: JsonValue | undefined = useWatch<FormConfig>({ name: settingKey });
  const { releaseFromPendingRun } = useRunUploads();
  const { onChange } = field;

  const setItem = useCallback(
    (index: number, item: AlignmentItemMap, coding?: ItemCoding) => {
      const before = useDraftStore.getState();

      const current: JsonValue | undefined = getValues(settingKey);
      const key = itemKeys(settingKey, current)[index];

      if (coding !== undefined && key !== undefined) {
        before.park(key, coding);
      }

      const next = withItem(current, index, itemValue(item));
      const runId = before.draft.upload_run_id;

      onChange(toFormValue(next));

      if (runId !== undefined) {
        const after = { config: { ...before.draft.config, [settingKey]: next }, sources: before.draft.sources };

        releaseFromPendingRun(
          runId,
          releasedUploads(before, { draft: after, parked: useDraftStore.getState().parked }),
        );
      }
    },
    [getValues, onChange, releaseFromPendingRun, settingKey],
  );

  const items = settingItems(value);
  const keys = useMemo(() => itemKeys(settingKey, value), [settingKey, value]);

  if (items.length === 0) {
    return <span className="text-muted-foreground text-xs">No alignment</span>;
  }

  return (
    <div className="grid gap-2">
      {items.map((item, index) => (
        <AlignmentCard
          // oxlint-disable-next-line react/no-array-index-key -- an item has no identity but its number, which the preview and the messages name
          key={index}
          command={command}
          settingKey={settingKey}
          itemKey={keys[index] ?? ""}
          index={index}
          item={item}
          setItem={setItem}
        />
      ))}
    </div>
  );
}

function AlignmentCard({
  command,
  settingKey,
  itemKey,
  index,
  item,
  setItem,
}: {
  command: WebCommand;
  settingKey: string;
  itemKey: string;
  index: number;
  item: JsonValue;
  setItem: SetItem;
}) {
  const form = useMemo(() => itemForm(item), [item]);

  return (
    <section
      aria-label={`Alignment ${index + 1}`}
      className="bg-card grid min-w-0 gap-2.5 rounded-lg border px-3 py-2.5"
    >
      {form === undefined ? (
        <span className="text-destructive text-xs">
          Alignment {index + 1} has keys the form cannot edit: {JSON.stringify(item)}
        </span>
      ) : (
        <AlignmentItemForm
          command={command}
          settingKey={settingKey}
          itemKey={itemKey}
          index={index}
          map={form.map}
          problems={form.problems}
          setItem={setItem}
        />
      )}
    </section>
  );
}

function AlignmentItemForm({
  command,
  settingKey,
  itemKey: key,
  index,
  map,
  problems,
  setItem,
}: {
  command: WebCommand;
  settingKey: string;
  itemKey: string;
  index: number;
  map: AlignmentItemMap;
  problems: readonly FieldProblem[];
  setItem: SetItem;
}) {
  const view = useContext(PartitionViewContext);
  const parked = useDraftStore((state) => state.parked[key]) ?? NO_CODING;
  const [customPicked, setCustomPicked] = useState(false);
  const coding = keptCoding(map, parked);
  const mode = shownMode(map, customPicked);
  const number = index + 1;
  const previewed = settingKey === ALIGNMENT_SETTING;
  const keys = commandSettings(command).alignment_item_keys;

  const setCoding = useCallback(
    (next: ItemCoding) => setItem(index, codingItem(map, next, view.annotationRead), next),
    [index, map, setItem, view.annotationRead],
  );

  const onMode = useCallback(
    (event: React.ChangeEvent<HTMLSelectElement>) => {
      const next = PARTITION_MODES.find((option) => option.mode === event.target.value)?.mode ?? "whole";

      setCustomPicked(next === "custom");
      setItem(index, modeItem({ item: map, mode: next, kept: parked, annotationRead: view.annotationRead }), coding);
    },
    [coding, index, map, parked, setItem, view.annotationRead],
  );

  const setRules = useCallback(
    (partitions: AlignmentItemMap["partitions"]) =>
      setItem(
        index,
        partitions === undefined
          ? modeItem({ item: map, mode: "whole", kept: coding, annotationRead: view.annotationRead })
          : { ...map, partitions },
      ),
    [coding, index, map, setItem, view.annotationRead],
  );

  const facts = previewed ? view.facts?.alignments.find((alignment) => alignment.number === number) : undefined;
  const annotation = previewed ? view.facts?.annotations?.find((entry) => entry.alignment === number) : undefined;

  return (
    <>
      <ItemHeader index={index} map={map} facts={facts} problems={problems} setItem={setItem} />
      {itemProblems(problems).map((problem) => (
        <span key={problem} className="text-destructive text-xs">
          {problem}
        </span>
      ))}
      {keys.includes("annotation") && (
        <CodingRow
          command={command}
          itemKey={key}
          number={number}
          coding={coding}
          framed={keys.includes("reading_frame")}
          inItem={map.annotation !== undefined || map.reading_frame !== undefined}
          factsText={annotation === undefined ? undefined : annotationFactsText(annotation)}
          setCoding={setCoding}
        />
      )}
      {keys.includes("partitions") && (
        <ModeSelect id={`partition-mode-${settingKey}-${number}`} mode={mode} coding={coding} onMode={onMode} />
      )}
      {keys.includes("partitions") && mode === "custom" && (
        <PartitionRulesEditor
          command={command}
          number={previewed ? number : undefined}
          rules={map.partitions}
          problems={problems}
          coding={coding}
          annotation={annotation}
          setRules={setRules}
        />
      )}
      {previewed && keys.includes("partitions") && <PartitionPreviewView number={number} whole={mode === "whole"} />}
    </>
  );
}

function ItemHeader({
  index,
  map,
  facts,
  problems,
  setItem,
}: {
  index: number;
  map: AlignmentItemMap;
  facts: AlignmentFacts | undefined;
  problems: readonly FieldProblem[];
  setItem: SetItem;
}) {
  const onName = useCallback(
    (event: React.ChangeEvent<HTMLInputElement>) => {
      const { name: _name, ...rest } = map;
      const name = event.target.value;

      setItem(index, name === "" ? rest : { ...rest, name });
    },
    [index, map, setItem],
  );

  return (
    <div className="flex min-w-0 flex-wrap items-center gap-x-3 gap-y-1">
      <span className="truncate font-mono text-xs font-bold" title={map.path}>
        {baseName(map.path)}
      </span>
      {facts !== undefined && (
        <span className="text-muted-foreground text-xs">
          {facts.sequences} sequences, {facts.max_length.toLocaleString("en-US")} sites
        </span>
      )}
      <Input
        type="text"
        aria-label={`Name of alignment ${index + 1}`}
        placeholder={`Name (default ${index + 1})`}
        value={map.name ?? ""}
        onChange={onName}
        aria-invalid={hasFieldProblem(problems, NAME_PATH)}
        className="ml-auto h-7 w-36 font-mono text-xs"
      />
    </div>
  );
}

function ModeSelect({
  id,
  mode,
  coding,
  onMode,
}: {
  id: string;
  mode: PartitionMode;
  coding: ItemCoding;
  onMode: (event: React.ChangeEvent<HTMLSelectElement>) => void;
}) {
  return (
    <div className="flex flex-wrap items-center gap-2">
      <label htmlFor={id} className="text-sm">
        Partitions
      </label>
      <NativeSelect id={id} size="sm" value={mode} onChange={onMode}>
        {PARTITION_MODES.map((option) => (
          <NativeSelectOption key={option.mode} value={option.mode} disabled={!modeAvailable(option, coding)}>
            {modeAvailable(option, coding)
              ? option.label
              : `${option.label} (needs an annotation${option.coding === "any" ? " or a reading frame" : ""})`}
          </NativeSelectOption>
        ))}
      </NativeSelect>
    </div>
  );
}

function CodingRow({
  command,
  itemKey,
  number,
  coding,
  framed,
  inItem,
  factsText,
  setCoding,
}: {
  command: WebCommand;
  itemKey: string;
  number: number;
  coding: ItemCoding;
  framed: boolean;
  inItem: boolean;
  factsText: string | undefined;
  setCoding: (next: ItemCoding) => void;
}) {
  const view = useContext(PartitionViewContext);
  const { dialog, busy } = useAnnotationDrop(command, itemKey, setCoding);
  const onChoose = useCallback(() => dialog.open(), [dialog]);
  const onRemove = useCallback(() => setCoding({}), [setCoding]);

  const problems = slotProblems("annotation", view.facts).filter((problem) =>
    problem.startsWith(`Alignment ${number}:`),
  );

  return (
    <div {...dialog.getRootProps({ className: "grid gap-1" })}>
      <input {...dialog.getInputProps()} aria-label={`Annotation of alignment ${number}`} />
      <div className="flex flex-wrap items-center gap-2">
        <span className="text-sm">Annotation</span>
        {coding.annotation === undefined ? (
          <Button type="button" variant="outline" size="sm" onClick={onChoose} disabled={busy}>
            <FileUp aria-hidden />
            Add GFF3
          </Button>
        ) : (
          <>
            <span className="truncate font-mono text-xs" title={coding.annotation}>
              {baseName(coding.annotation)}
            </span>
            <Tooltip>
              <TooltipTrigger
                render={
                  <Button
                    type="button"
                    variant="ghost"
                    size="icon-sm"
                    aria-label={`Remove the annotation of alignment ${number}`}
                    onClick={onRemove}
                  >
                    <X aria-hidden />
                  </Button>
                }
              />
              <TooltipContent>Remove the annotation</TooltipContent>
            </Tooltip>
          </>
        )}
        {framed && coding.annotation === undefined && (
          <ReadingFrameSelect number={number} frame={coding.reading_frame} setCoding={setCoding} />
        )}
      </div>
      {coding.annotation !== undefined && !inItem && (
        <span className="text-muted-foreground text-xs">Kept for the partition modes; the whole file ignores it</span>
      )}
      {factsText !== undefined && <span className="text-muted-foreground text-xs">{factsText}</span>}
      {problems.map((problem) => (
        <span key={problem} className="text-destructive text-xs">
          {problem}
        </span>
      ))}
    </div>
  );
}

function ReadingFrameSelect({
  number,
  frame,
  setCoding,
}: {
  number: number;
  frame: number | undefined;
  setCoding: (next: ItemCoding) => void;
}) {
  const onFrame = useCallback(
    (event: React.ChangeEvent<HTMLSelectElement>) => {
      const next = READING_FRAMES.find((candidate) => `${candidate}` === event.target.value);

      setCoding(next === undefined ? {} : { reading_frame: next });
    },
    [setCoding],
  );

  return (
    <NativeSelect
      size="sm"
      aria-label={`Reading frame of alignment ${number}`}
      value={frame === undefined ? "" : `${frame}`}
      onChange={onFrame}
    >
      <NativeSelectOption value="">No reading frame</NativeSelectOption>
      {READING_FRAMES.map((option) => (
        <NativeSelectOption key={option} value={`${option}`}>
          Coding from site {option}
        </NativeSelectOption>
      ))}
    </NativeSelect>
  );
}

type SetItem = (index: number, item: AlignmentItemMap, coding?: ItemCoding) => void;
