import { type WebCommand, errorMessage } from "@neherlab/app-contracts";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import { useToastManager } from "@neherlab/design/ui/toast";
import { useCallback, useLayoutEffect, useMemo, useRef, useState } from "react";
import { type DropzoneState, useDropzone } from "react-dropzone";

import { ANNOTATION_SLOT, type ItemCoding } from "../settings/alignmentItems";
import { useDraftStore } from "../store/draft";
import { takenFiles } from "../store/draftSchema";
import { attachedFiles, fileSource } from "./draftFiles";
import { dropzoneAccept } from "./fileAccept";

export function useAnnotationDrop(
  command: WebCommand,
  itemKey: string,
  setCoding: (next: ItemCoding) => void,
): AnnotationDrop {
  const upload = useAnnotationUpload();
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
    (files: File[]) => {
      const [file] = files;

      if (file === undefined) {
        return;
      }

      setBusy(true);

      try {
        upload(file, itemKey, (path) => {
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

  const onDropAccepted = useCallback((files: File[]) => add(files), [add]);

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

function useAnnotationUpload(): (file: File, itemKey: string, apply: (path: string) => boolean) => void {
  const setSource = useDraftStore((state) => state.setSource);

  return useCallback(
    (file: File, itemKey: string, apply: (path: string) => boolean) => {
      const { draft, files } = useDraftStore.getState();
      const [added] = attachedFiles([file], takenFiles(draft, files, [itemKey]));

      if (added !== undefined && apply(added.name)) {
        setSource(itemKey, fileSource([added]), [added]);
      }
    },
    [setSource],
  );
}
