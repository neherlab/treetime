import { Alert, AlertAction, AlertDescription, AlertTitle } from "@neherlab/design/ui/alert";
import { Button } from "@neherlab/design/ui/button";
import { Checkbox } from "@neherlab/design/ui/checkbox";
import { Label } from "@neherlab/design/ui/label";
import { Tooltip, TooltipContent, TooltipTrigger } from "@neherlab/design/ui/tooltip";
import { useCallback, useId } from "react";
import TriangleAlert from "~icons/lucide/triangle-alert";
import X from "~icons/lucide/x";

import { useBrowserBackend } from "../browser-backend";
import { usePreferencesStore } from "../store/preferences";
import { MEMORY_WARNING_COMMAND, showsMemoryWarning, useDismissedMemoryWarnings } from "./buildMemory";

export function BuildMemoryWarning({ scope, buildsTree }: { scope: string; buildsTree: boolean }) {
  const inBrowser = useBrowserBackend() !== null;
  const preference = usePreferencesStore((state) => state.preferences.show_web_build_memory_warning);
  const setBuildMemoryWarning = usePreferencesStore((state) => state.setBuildMemoryWarning);
  const dismissed = useDismissedMemoryWarnings((state) => state.scopes.has(scope));
  const dismissScope = useDismissedMemoryWarnings((state) => state.dismiss);
  const checkboxId = useId();

  const dismiss = useCallback(() => dismissScope(scope), [dismissScope, scope]);
  const neverShow = useCallback(() => setBuildMemoryWarning(false), [setBuildMemoryWarning]);

  if (!showsMemoryWarning({ inBrowser, buildsTree, preference, dismissed })) {
    return null;
  }

  return (
    <Alert variant="warning">
      <TriangleAlert aria-hidden />
      <AlertTitle>A tree build can run out of browser memory</AlertTitle>
      <AlertDescription>
        <p>The TreeTime CLI and the desktop app have no browser memory limit.</p>
        <div className="flex items-center gap-2">
          <Checkbox id={checkboxId} checked={false} onCheckedChange={neverShow} />
          <Label htmlFor={checkboxId}>Never show again</Label>
        </div>
        <p>The command palette command “{MEMORY_WARNING_COMMAND}” turns it on again.</p>
      </AlertDescription>
      <AlertAction>
        <Tooltip>
          <TooltipTrigger
            render={
              <Button type="button" variant="ghost" size="icon-sm" aria-label="Close" onClick={dismiss}>
                <X aria-hidden />
              </Button>
            }
          />
          <TooltipContent>Hide this warning</TooltipContent>
        </Tooltip>
      </AlertAction>
    </Alert>
  );
}
