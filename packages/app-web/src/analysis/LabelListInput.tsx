import { sameJson } from "@neherlab/app-ui/settings/json";
import { Textarea } from "@neherlab/design/ui/textarea";
import { useCallback, useState } from "react";

import { blocksText, textBlocks } from "../settings/partitionRules";

export function LabelListInput({
  blocks,
  onText,
  ...props
}: Omit<React.ComponentProps<typeof Textarea>, "value" | "onChange"> & {
  blocks: readonly (readonly string[])[];
  onText: (text: string) => void;
}) {
  const [text, setText] = useState(() => blocksText(blocks));

  const shown = sameJson(
    textBlocks(text),
    blocks.map((block) => [...block]),
  )
    ? text
    : blocksText(blocks);

  const onChange = useCallback(
    (event: React.ChangeEvent<HTMLTextAreaElement>) => {
      setText(event.target.value);
      onText(event.target.value);
    },
    [onText],
  );

  return <Textarea {...props} rows={3} value={shown} onChange={onChange} />;
}
