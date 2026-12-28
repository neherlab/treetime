import type { JsonValue } from "@neherlab/app-contracts";

import type { DraftSource } from "../preferences/schema";
import { useDraftStore } from "../store/draft";
import type { InputFile } from "../store/runs";

export function applyDraftInputs(assignments: readonly DraftInput[]) {
  const { draft, assignInputs } = useDraftStore.getState();

  assignInputs(
    {
      config: { ...draft.config, ...Object.fromEntries(assignments.map(({ key, value }) => [key, value])) },
      sources: { ...draft.sources, ...Object.fromEntries(assignments.map(({ key, source }) => [key, source])) },
    },
    assignments.map(({ key }) => key),
    assignments.flatMap(({ files }) => files),
  );
}

export interface DraftInput {
  key: string;
  value: JsonValue;
  source: DraftSource;
  files: readonly InputFile[];
}
