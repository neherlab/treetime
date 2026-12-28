import { Alert, AlertAction, AlertDescription, AlertTitle } from "@neherlab/design/ui/alert";
import { Button } from "@neherlab/design/ui/button";
import FileX from "~icons/lucide/file-x";
import X from "~icons/lucide/x";

import { useDraftStore } from "../store/draft";
import { droppedFilesText } from "../store/draftSchema";

export function DroppedFilesNotice() {
  const dropped = useDraftStore((state) => state.draft.dropped);
  const dismiss = useDraftStore((state) => state.dismissDropped);
  const labels = Object.values(dropped);

  if (labels.length === 0) {
    return null;
  }

  return (
    <Alert variant="warning">
      <FileX aria-hidden />
      <AlertTitle>Some input files were left out</AlertTitle>
      <AlertDescription className="[overflow-wrap:anywhere]">{droppedFilesText(labels)}</AlertDescription>
      <AlertAction>
        <Button type="button" variant="ghost" size="icon-sm" aria-label="Dismiss the note" onClick={dismiss}>
          <X aria-hidden />
        </Button>
      </AlertAction>
    </Alert>
  );
}
