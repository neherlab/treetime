import type { WebCommand, DataIndex, IndexedDataset } from "@neherlab/app-contracts";
import { useQuery } from "@tanstack/react-query";
import { useNavigate } from "@tanstack/react-router";
import { useCallback } from "react";

import { ANNOTATION_SLOT } from "../settings/alignmentItems";
import { inputSettingKeys } from "../settings/inputs";
import { useDraftStore } from "../store/draft";
import { applyDraftInputs, type DraftInput } from "./draftInputs";
import {
  type ConfigInput,
  configInputs,
  datasetDraft,
  DATA_INDEX_FILE,
  indexedDatasetInputs,
  type AppConfig,
  exampleDataUrl,
  fetchExampleFile,
  fetchExampleIndex,
  uploadedConfigInputs,
} from "./exampleData";
import { draftUploadPaths, type StoredFile, storedSource, storedValue } from "./fileSelection";
import { claimInputs } from "./inputClaims";
import { type ConfigLoadResult, SUPERSEDED, useConfigLoader } from "./useConfigLoader";
import { useRunUploads } from "./useRunUploads";

export function useExampleIndex(): ExampleIndexQuery {
  const base = exampleDataBase();

  const { data, error } = useQuery({
    queryKey: ["example-data", exampleDataUrl(base, DATA_INDEX_FILE)],
    queryFn: async ({ signal }) => fetchExampleIndex(base, signal),
    staleTime: Infinity,
  });

  return { data, error };
}

export function useExampleConfigLoader() {
  const loadConfig = useConfigLoader();
  const { uploadRun, uploadFiles, releaseFromPendingRun } = useRunUploads();

  return useCallback(
    async (config: AppConfig): Promise<ConfigLoadResult> => {
      const { command } = useDraftStore.getState().draft;
      const isCurrent = claimInputs([...new Set([...inputSettingKeys(command), ...inputSettingKeys(config.command)])]);
      const runId = await uploadRun(config.command);
      const { draft, parked } = useDraftStore.getState();
      const replaces = draftUploadPaths(draft, parked);
      const uploaded: UploadedConfigInput[] = [];

      const releaseUploaded = () =>
        releaseFromPendingRun(
          runId,
          uploaded.flatMap(({ stored }) => stored.map((file) => file.path)),
        );

      const loading = uploadConfigInputs(
        config,
        async (files) => (isCurrent(runId) ? uploadFiles(runId, files, replaces) : undefined),
        uploaded,
      ).then(async (complete) =>
        complete
          ? loadConfig(config.content, config.command, {
              uploaded: uploadedConfigInputs(uploaded, runId),
              isCurrent: () => isCurrent(runId),
            })
          : SUPERSEDED,
      );

      void loading.catch(releaseUploaded);

      const result = await loading;

      if (!result.loaded) {
        releaseUploaded();
      }

      return result;
    },
    [loadConfig, releaseFromPendingRun, uploadFiles, uploadRun],
  );
}

export function useDatasetLoader() {
  const navigate = useNavigate();
  const { uploadRun, uploadFiles, release, releaseFromPendingRun } = useRunUploads();

  return useCallback(
    async (dataset: IndexedDataset, command: WebCommand) => {
      const inputs = indexedDatasetInputs(dataset, command);

      const isCurrent = claimInputs(inputs.map((input) => input.key));
      const files = await Promise.all(inputs.map(async (input) => fetchExampleFile(exampleDataBase(), input.path)));

      if (!isCurrent()) {
        return;
      }

      const runId = await uploadRun(command);

      if (!isCurrent(runId)) {
        return;
      }

      const replaced = new Set(inputs.map((input) => input.key));
      const { draft, parked } = useDraftStore.getState();
      const stored = await uploadFiles(runId, files, draftUploadPaths(draft, parked, replaced));

      if (!isCurrent(runId)) {
        releaseFromPendingRun(
          runId,
          stored.map((file) => file.path),
        );

        return;
      }

      applyDatasetDraft(
        inputs.flatMap((input, index) => {
          const file = stored.slice(index, index + 1);
          const value = storedValue(file, input.list);

          return value === undefined
            ? []
            : [{ key: input.key, value, source: { ...storedSource(file), origin: "upload", run_id: runId } }];
        }),
        release,
      );
      await navigate({ to: "/new" });
    },
    [navigate, release, releaseFromPendingRun, uploadFiles, uploadRun],
  );
}

function applyDatasetDraft(inputs: readonly DraftInput[], release: (runId: string, paths: readonly string[]) => void) {
  const { assignments, parked } = datasetDraft(inputs);

  applyDraftInputs(assignments, release);

  if (parked !== undefined) {
    const { setSource, park } = useDraftStore.getState();

    setSource(ANNOTATION_SLOT, parked.source);
    park(parked.key, parked.coding);
  }
}

export function exampleDataBase(): string {
  return import.meta.env.BASE_URL;
}

export interface ExampleIndexQuery {
  data: DataIndex | undefined;
  error: Error | null;
}

async function uploadConfigInputs(
  config: AppConfig,
  upload: (files: readonly File[]) => Promise<StoredFile[] | undefined>,
  uploaded: UploadedConfigInput[],
): Promise<boolean> {
  for (const input of configInputs(config)) {
    const files = await Promise.all(input.files.map(async ({ path }) => fetchExampleFile(exampleDataBase(), path)));
    const stored = await upload(files);

    if (stored === undefined) {
      return false;
    }

    uploaded.push({ input, stored });
  }

  return true;
}

interface UploadedConfigInput {
  input: ConfigInput;
  stored: StoredFile[];
}
