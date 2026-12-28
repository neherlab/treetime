import type { JsonValue } from "@neherlab/app-contracts";
import { isString } from "@neherlab/app-ui/settings/json";
import { useCallback, useMemo } from "react";
import { useFormContext } from "react-hook-form";

import type { DraftSource } from "../preferences/schema";
import { useDraftStore } from "../store/draft";
import { takenFiles } from "../store/draftSchema";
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
  addPendingFiles: (key: string, pending: Promise<readonly File[]>, list: boolean, example?: string) => Promise<void>;
  attachTemplateFiles: (key: string, files: readonly File[]) => void;
  removeTemplateFile: (key: string, name: string) => void;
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
        assign(key, value, sources[key] ?? fileSource(files), files);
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
    async (key: string, pending: Promise<readonly File[]>, list: boolean, example?: string) => {
      const { epoch } = useDraftStore.getState();
      const isCurrent = claimInputs([key]);
      const selected = filesForSetting(await pending, list);

      if (selected.length === 0 || !isCurrent()) {
        return;
      }

      const { draft, files, epoch: current } = useDraftStore.getState();
      const added = attachedFiles(selected, takenFiles(draft, files, [key]));
      const value = fileValue(added, list);

      if (value === undefined) {
        return;
      }

      const source = fileSource(added, new Map(example === undefined ? [] : added.map(({ name }) => [name, example])));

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

  const attachTemplateFiles = useCallback(
    (key: string, selected: readonly File[]) => {
      const { draft, files } = useDraftStore.getState();
      const own = draft.sources[key];
      const added = attachedFiles(selected, takenFiles(draft, files, [key]), templateFolder(draft.config[key]));
      const kept = templateFiles(own, files).filter((file) => !added.some(({ name }) => name === file.name));

      setTemplateFiles(setSource, key, [...kept, ...added]);
    },
    [setSource],
  );

  const removeTemplateFile = useCallback(
    (key: string, name: string) => {
      const { draft, files } = useDraftStore.getState();

      setTemplateFiles(
        setSource,
        key,
        templateFiles(draft.sources[key], files).filter((file) => file.name !== name),
      );
    },
    [setSource],
  );

  return useMemo(
    () => ({ assign, assignAll, clear, addFiles, addPendingFiles, attachTemplateFiles, removeTemplateFile }),
    [addFiles, addPendingFiles, assign, assignAll, attachTemplateFiles, clear, removeTemplateFile],
  );
}

export function templateFiles(
  source: DraftSource | undefined,
  files: Readonly<Record<string, InputFile>>,
): InputFile[] {
  return (source?.files ?? []).flatMap(({ name }) => {
    const file = files[name];

    return file === undefined ? [] : [file];
  });
}

function setTemplateFiles(
  setSource: (key: string, source: DraftSource | undefined, files?: readonly InputFile[]) => void,
  key: string,
  files: readonly InputFile[],
): void {
  setSource(key, files.length === 0 ? undefined : fileSource(files), files);
}

function templateFolder(template: JsonValue | undefined): string {
  return isString(template) ? template.slice(0, template.lastIndexOf("/") + 1) : "";
}
