import type { CdsFacts, PartitionRule } from "@neherlab/app-contracts";
import { Button } from "@neherlab/design/ui/button";
import { NativeSelect, NativeSelectOption } from "@neherlab/design/ui/native-select";
import { cn } from "cn";
import { useCallback, useMemo } from "react";
import { Header, ListBoxItem, ListBoxSection, type Selection } from "react-aria-components";

import {
  AXIS_CHOICES,
  type AxisValue,
  axisState,
  axisValue,
  cdsGroups,
  type GeneGroup,
  withGroupToggled,
  withLabelSelection,
  withLabelText,
} from "../settings/partitionRules";
import { LabelListBox, LabelPopover } from "./LabelPopover";

export function CdsPicker({
  label,
  value,
  cds,
  invalid,
  onChange,
}: {
  label: string;
  value: PartitionRule["cds"];
  cds: readonly CdsFacts[];
  invalid: boolean;
  onChange: (value: AxisValue<string>) => void;
}) {
  const state = axisState(value);
  const listed = state.choice === "together" || state.choice === "apart";
  const groups = useMemo(() => cdsGroups(cds), [cds]);
  const selectedKeys = useMemo(() => new Set(state.selected), [state.selected]);

  const onChoice = useCallback(
    (event: React.ChangeEvent<HTMLSelectElement>) => {
      const choice = AXIS_CHOICES.find((option) => option.choice === event.target.value)?.choice ?? "all";

      onChange(axisValue(choice, state.selected));
    },
    [onChange, state.selected],
  );

  const onSelection = useCallback(
    (keys: Selection) => {
      const labels = [...state.selected, ...cds.map((entry) => entry.label)];

      onChange(withLabelSelection(value, keys === "all" ? labels : labels.filter((label) => keys.has(label))));
    },
    [cds, onChange, state.selected, value],
  );

  const onText = useCallback((text: string) => onChange(withLabelText(value, text)), [onChange, value]);

  const onGene = useCallback(
    (group: GeneGroup) => onChange(withLabelSelection(value, withGroupToggled(state.selected, group))),
    [onChange, state.selected, value],
  );

  return (
    <div className="flex items-center gap-1">
      <NativeSelect size="sm" aria-label={label} value={state.choice} onChange={onChoice} aria-invalid={invalid}>
        {AXIS_CHOICES.map((option) => (
          <NativeSelectOption key={option.choice} value={option.choice}>
            {`CDSs: ${option.label.toLowerCase()}`}
          </NativeSelectOption>
        ))}
      </NativeSelect>
      {listed && (
        <LabelPopover label={label} noun="CDS" blocks={state.blocks} invalid={invalid} onText={onText}>
          <GeneButtons groups={groups} selected={state.selected} onGene={onGene} />
          <LabelListBox label={label} selectedKeys={selectedKeys} onSelectionChange={onSelection}>
            {groups.map((group) => (
              <ListBoxSection key={group.gene ?? ""} className="pb-1">
                {group.gene !== undefined && groups.length > 1 && (
                  <Header className="text-muted-foreground px-2 py-1 text-xs">Gene {group.gene}</Header>
                )}
                {group.cds.map((entry) => (
                  <CdsOption key={entry.label} entry={entry} />
                ))}
              </ListBoxSection>
            ))}
          </LabelListBox>
        </LabelPopover>
      )}
    </div>
  );
}

function GeneButtons({
  groups,
  selected,
  onGene,
}: {
  groups: readonly GeneGroup[];
  selected: readonly string[];
  onGene: (group: GeneGroup) => void;
}) {
  const shared = groups.filter((group) => group.gene !== undefined && group.cds.length > 1);

  if (shared.length === 0) {
    return null;
  }

  return (
    <fieldset aria-label="Genes" className="m-0 flex min-w-0 flex-wrap gap-1 border-0 p-0">
      {shared.map((group) => (
        <GeneButton key={group.gene} group={group} selected={selected} onGene={onGene} />
      ))}
    </fieldset>
  );
}

function GeneButton({
  group,
  selected,
  onGene,
}: {
  group: GeneGroup;
  selected: readonly string[];
  onGene: (group: GeneGroup) => void;
}) {
  const onClick = useCallback(() => onGene(group), [group, onGene]);
  const pressed = group.cds.every((entry) => selected.includes(entry.label));

  return (
    <Button
      type="button"
      variant="outline"
      size="sm"
      aria-pressed={pressed}
      title={`Every CDS of gene ${group.gene ?? ""}: ${group.cds.map((entry) => entry.label).join(", ")}`}
      onClick={onClick}
      className="aria-pressed:bg-accent h-7 font-mono text-xs"
    >
      {group.gene}
    </Button>
  );
}

function CdsOption({ entry }: { entry: CdsFacts }) {
  const empty = entry.owned_sites === 0;

  return (
    <ListBoxItem
      id={entry.label}
      textValue={entry.label}
      className={cn(
        "data-focus-visible:ring-ring/50 data-hovered:bg-accent data-selected:bg-selected flex cursor-pointer items-center gap-2 rounded-sm px-2 py-1 text-sm outline-none data-focus-visible:ring-2",
        empty && "text-muted-foreground",
      )}
    >
      <span className="font-mono">{entry.label}</span>
      <span className="text-muted-foreground ml-auto text-xs tabular-nums">
        {entry.owned_sites === undefined
          ? `${entry.coding_length.toLocaleString("en-US")} coding sites`
          : `${entry.owned_sites.toLocaleString("en-US")} sites`}
      </span>
    </ListBoxItem>
  );
}
