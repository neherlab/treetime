import type { JsonValue } from "@neherlab/app-contracts";
import { useCallback, useMemo } from "react";
import { useFormContext } from "react-hook-form";

import type { DraftSource } from "../preferences/schema";
import { useDraftStore } from "../store/draft";
import { keptFiles } from "../store/draftSchema";
import type { InputFile } from "../store/runs";
import { attachedFiles, fileSource, fileValue, type InputAssignment } from "./draftFiles";
import { applyDraftInputs } from "./draftInputs";
import { filesForSetting } from "./fileSelection";
import { toFormValue, type FormConfig } from "./formValues";
import { claimInputs } from "./inputClaims";

interface InputActions {
  assign: (key: string, value: JsonValue, source: DraftSource, files: readonly InputFile[]) => void;
  assignAll: (assignments: readonly InputAssignment[], sources: Readonly<Record<string, DraftSource>>) => void;
  clear: (key: string, emptyValue: JsonValue | undefined) => void;
  addFiles: (key: string, files: readonly File[], list: boolean) => Promise<void>;
  addPendingFiles: (key: string, pending: Promise<readonly File[]>, list: boolean) => Promise<void>;
}

export function useInputActions(): InputActions {
  const { setValue } = useFormContext<FormConfig>();
  const setSource = useDraftStore((state) => state.setSource);

  const assign = useCallback(
    (key: string, value: JsonValue, source: DraftSource, files: readonly InputFile[]) => {
      setValue(key, toFormValue(value), { shouldDirty: true, shouldValidate: true });
      setSource(key, source, files);
    },
    [setSource, setValue],
  );

  const assignAll = useCallback(
    (assignments: readonly InputAssignment[], sources: Readonly<Record<string, DraftSource>>) => {
      for (const { key, value, files } of assignments) {
        assign(key, value, sources[key] ?? fileSource(files, "file"), files);
      }
    },
    [assign],
  );

  const clear = useCallback(
    (key: string, emptyValue: JsonValue | undefined) => {
      setValue(key, toFormValue(emptyValue), { shouldDirty: true, shouldValidate: true });
      setSource(key, undefined);
    },
    [setSource, setValue],
  );

  const addPendingFiles = useCallback(
    async (key: string, pending: Promise<readonly File[]>, list: boolean) => {
      const { epoch } = useDraftStore.getState();
      const isCurrent = claimInputs([key]);
      const selected = filesForSetting(await pending, list);

      if (selected.length === 0 || !isCurrent()) {
        return;
      }

      const { draft, files, parked, epoch: current } = useDraftStore.getState();
      const { [key]: _replaced, ...others } = draft.sources;
      const added = attachedFiles(selected, keptFiles({ config: draft.config, sources: others }, parked, files));
      const value = fileValue(added, list);

      if (value === undefined) {
        return;
      }

      const source = fileSource(added, "file");

      if (current === epoch) {
        assign(key, value, source, added);
      } else {
        applyDraftInputs([{ key, value, source, files: added }]);
      }
    },
    [assign],
  );

  const addFiles = useCallback(
    async (key: string, files: readonly File[], list: boolean) => {
      if (filesForSetting(files, list).length > 0) {
        await addPendingFiles(key, Promise.resolve(files), list);
      }
    },
    [addPendingFiles],
  );

  return useMemo(
    () => ({ assign, assignAll, clear, addFiles, addPendingFiles }),
    [addFiles, addPendingFiles, assign, assignAll, clear],
  );
}
