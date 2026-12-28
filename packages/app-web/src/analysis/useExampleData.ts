import type { DataIndex, IndexedDataset, WebCommand } from "@neherlab/app-contracts";
import { useQuery } from "@tanstack/react-query";
import { useNavigate } from "@tanstack/react-router";
import { useCallback } from "react";

import { ANNOTATION_SLOT } from "../settings/alignmentItems";
import { inputSettingKeys } from "../settings/inputs";
import { useDraftStore } from "../store/draft";
import { keptFiles } from "../store/draftSchema";
import { inputFile } from "../store/runs";
import { attachedFiles, fileSource, fileValue } from "./draftFiles";
import { applyDraftInputs, type DraftInput } from "./draftInputs";
import {
  type AppConfig,
  DATA_INDEX_FILE,
  datasetDraft,
  exampleDataUrl,
  fetchExampleFile,
  fetchExampleIndex,
  indexedDatasetInputs,
} from "./exampleData";
import { claimInputs } from "./inputClaims";
import { type ConfigLoadResult, SUPERSEDED, useConfigLoader } from "./useConfigLoader";

export function useExampleIndex(): ExampleIndexQuery {
  const base = exampleDataBase();

  const { data, error } = useQuery({
    queryKey: ["example-data", exampleDataUrl(base, DATA_INDEX_FILE)],
    queryFn: async ({ signal }) => fetchExampleIndex(base, signal),
    staleTime: Infinity,
    retry: false,
  });

  return { data, error };
}

export function useExampleConfigLoader() {
  const loadConfig = useConfigLoader();

  return useCallback(
    async (config: AppConfig): Promise<ConfigLoadResult> => {
      const { command } = useDraftStore.getState().draft;
      const isCurrent = claimInputs([...new Set([...inputSettingKeys(command), ...inputSettingKeys(config.command)])]);

      const inputs = await Promise.all(
        config.files.map(async ({ path, name }) => inputFile(name, await fetchExampleFile(exampleDataBase(), path))),
      );

      if (!isCurrent()) {
        return SUPERSEDED;
      }

      return loadConfig(config.content, config.command, {
        files: { inputs, origin: "dataset", data: new Map(config.files.map(({ path, name }) => [name, path])) },
        isCurrent,
      });
    },
    [loadConfig],
  );
}

export function useDatasetLoader() {
  const navigate = useNavigate();

  return useCallback(
    async (dataset: IndexedDataset, command: WebCommand) => {
      const inputs = indexedDatasetInputs(dataset, command);
      const isCurrent = claimInputs(inputs.map((input) => input.key));
      const fetched = await Promise.all(inputs.map(async (input) => fetchExampleFile(exampleDataBase(), input.path)));

      if (!isCurrent()) {
        return;
      }

      const { draft, files, parked } = useDraftStore.getState();
      const replaced = new Set<string>(inputs.map((input) => input.key));
      const others = Object.fromEntries(Object.entries(draft.sources).filter(([key]) => !replaced.has(key)));
      const added = attachedFiles(fetched, keptFiles({ config: draft.config, sources: others }, parked, files));

      applyDatasetDraft(
        inputs.flatMap((input, index) => {
          const file = added.slice(index, index + 1);
          const value = fileValue(file, input.list);
          const data = new Map(file.map(({ name }) => [name, input.path]));

          return value === undefined
            ? []
            : [{ key: input.key, value, source: fileSource(file, "dataset", data), files: file }];
        }),
      );
      await navigate({ to: "/new" });
    },
    [navigate],
  );
}

export function exampleDataBase(): string {
  return import.meta.env.BASE_URL;
}

export interface ExampleIndexQuery {
  data: DataIndex | undefined;
  error: Error | null;
}

function applyDatasetDraft(inputs: readonly DraftInput[]) {
  const { assignments, parked } = datasetDraft(inputs);

  applyDraftInputs(assignments);

  if (parked !== undefined) {
    const { setSource, park } = useDraftStore.getState();

    park(parked.key, parked.coding);
    setSource(ANNOTATION_SLOT, parked.source, parked.files);
  }
}
