import { sameJson } from "@neherlab/app-ui/settings/json";
import { Input } from "@neherlab/design/ui/input";
import { useCallback, useState } from "react";

import { spacedValues } from "../settings/partitionRules";

export function ListTextInput({
  values,
  onValuesChange,
  ...props
}: Omit<React.ComponentProps<typeof Input>, "type" | "value" | "onChange"> & {
  values: readonly string[];
  onValuesChange: (values: string[]) => void;
}) {
  const [text, setText] = useState(() => values.join(" "));
  const shown = sameJson(spacedValues(text), [...values]) ? text : values.join(" ");

  const onChange = useCallback(
    (event: React.ChangeEvent<HTMLInputElement>) => {
      setText(event.target.value);
      onValuesChange(spacedValues(event.target.value));
    },
    [onValuesChange],
  );

  return <Input {...props} type="text" value={shown} onChange={onChange} />;
}
