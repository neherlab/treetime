import { type AppCommand, errorMessage } from "@neherlab/app-contracts";
import { useToastManager } from "@neherlab/design/ui/toast";
import { useCallback, useLayoutEffect, useMemo, useRef, useState } from "react";
import { type DropzoneState, useDropzone } from "react-dropzone";

import { useHost } from "../host-context";
import { ANNOTATION_SLOT, type ItemCoding } from "../settings/alignmentItems";
import { commandSettings } from "../settings/catalog";
import { useDraftStore } from "../store/draft";
import { dropzoneAccept } from "./fileAccept";
import { storedSource } from "./fileSelection";
import { claimInputs } from "./inputClaims";
import { useRunUploads } from "./useRunUploads";

export function useAnnotationDrop(
  command: AppCommand,
  itemKey: string,
  setCoding: (next: ItemCoding) => void,
): AnnotationDrop {
  const upload = useAnnotationUpload(command);
  const toasts = useToastManager();
  const [busy, setBusy] = useState(false);
  const latest = useRef<LatestItem | undefined>(undefined);

  useLayoutEffect(() => {
    latest.current = { itemKey, setCoding };
  });

  useLayoutEffect(
    () => () => {
      latest.current = undefined;
    },
    [],
  );

  const accept = useMemo(
    () =>
      dropzoneAccept(commandSettings(command).inputs.find((slot) => slot.kind === ANNOTATION_SLOT)?.extensions ?? []),
    [command],
  );

  const add = useCallback(
    async (files: File[]) => {
      const [file] = files;

      if (file === undefined) {
        return;
      }

      setBusy(true);

      try {
        await upload(file, itemKey, (path) => {
          const item = latest.current;

          if (item?.itemKey !== itemKey) {
            return false;
          }

          item.setCoding({ annotation: path });

          return true;
        });
      } catch (error: unknown) {
        toasts.add({ title: "Annotation cannot be added", description: errorMessage(error) });
      } finally {
        setBusy(false);
      }
    },
    [itemKey, toasts, upload],
  );

  const onDropAccepted = useCallback((files: File[]) => void add(files), [add]);

  const dialog = useDropzone({ multiple: false, noClick: true, noKeyboard: true, ...accept, onDropAccepted });

  return { dialog, busy };
}

export interface AnnotationDrop {
  dialog: DropzoneState;
  busy: boolean;
}

interface LatestItem {
  itemKey: string;
  setCoding: (next: ItemCoding) => void;
}

function useAnnotationUpload(
  command: AppCommand,
): (file: File, itemKey: string, apply: (path: string) => boolean) => Promise<void> {
  const host = useHost();
  const setSource = useDraftStore((state) => state.setSource);
  const { uploadRun, uploadFiles, releaseFromPendingRun } = useRunUploads();

  return useCallback(
    async (file: File, itemKey: string, apply: (path: string) => boolean) => {
      const isCurrent = claimInputs([`${ANNOTATION_SLOT}\n${itemKey}`]);

      if (host !== null) {
        if (apply(host.pathForFile(file))) {
          setSource(ANNOTATION_SLOT, { label: file.name, size: file.size, origin: "local" });
        }

        return;
      }

      const runId = await uploadRun(command);

      if (!isCurrent(runId)) {
        return;
      }

      const stored = await uploadFiles(runId, [file], []);
      const [first] = stored;

      if (first === undefined) {
        return;
      }

      if (isCurrent(runId)) {
        setSource(ANNOTATION_SLOT, { ...storedSource(stored), origin: "upload", run_id: runId });

        if (apply(first.path)) {
          return;
        }
      }

      releaseFromPendingRun(
        runId,
        stored.map(({ path }) => path),
      );
    },
    [command, host, releaseFromPendingRun, setSource, uploadFiles, uploadRun],
  );
}
