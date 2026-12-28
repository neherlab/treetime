import { Button } from "@neherlab/design/ui/button";
import { Popover, PopoverContent, PopoverTrigger } from "@neherlab/design/ui/popover";
import { ListBox, type Selection } from "react-aria-components";
import ChevronDown from "~icons/lucide/chevron-down";

import { LabelListInput } from "./LabelListInput";

export function LabelPopover({
  label,
  noun,
  blocks,
  invalid,
  onText,
  children,
}: {
  label: string;
  noun: string;
  blocks: readonly (readonly string[])[];
  invalid: boolean;
  onText: (text: string) => void;
  children: React.ReactNode;
}) {
  return (
    <Popover>
      <PopoverTrigger
        render={
          <Button
            type="button"
            variant="outline"
            size="sm"
            aria-label={`${label}, selected`}
            aria-invalid={invalid}
            className="max-w-64"
          >
            <span className="truncate font-mono text-xs">{selectionText(blocks)}</span>
            <ChevronDown aria-hidden />
          </Button>
        }
      />
      <PopoverContent align="start" className="w-80 gap-2 p-2">
        <LabelListInput
          aria-label={`${label}, labels`}
          placeholder={`${noun} labels, one per line; a blank line starts a new block`}
          blocks={blocks}
          onText={onText}
          className="font-mono text-xs"
        />
        {children}
      </PopoverContent>
    </Popover>
  );
}

export function LabelListBox({
  label,
  selectedKeys,
  onSelectionChange,
  children,
}: {
  label: string;
  selectedKeys: ReadonlySet<string>;
  onSelectionChange: (keys: Selection) => void;
  children: React.ReactNode;
}) {
  return (
    <ListBox
      aria-label={label}
      selectionMode="multiple"
      escapeKeyBehavior="none"
      selectedKeys={selectedKeys}
      onSelectionChange={onSelectionChange}
      className="max-h-72 overflow-y-auto outline-none"
    >
      {children}
    </ListBox>
  );
}

function selectionText(blocks: readonly (readonly string[])[]): string {
  return blocks.length === 0 ? "None" : blocks.map((block) => block.join("+")).join(" | ");
}
