import { errorMessage } from "@neherlab/app-contracts";
import { toast } from "@neherlab/design/ui/toast";
import { useEffect, useRef } from "react";

import { fetchExampleFile } from "../analysis/exampleData";
import { exampleDataBase } from "../analysis/useExampleData";
import { useDraftStore } from "../store/draft";
import { droppedFilesMessage, exampleFiles, restoredDraft } from "../store/draftSchema";
import { usePreferencesStore } from "../store/preferences";
import { inputFile } from "../store/runs";
import { reportToConsole, type PreferencesStorage } from "./storage";
import { PreferencesSaver } from "./sync";

export function restorePreferences(storage: PreferencesStorage): string[] {
  usePreferencesStore.getState().load(storage.loadPreferences());

  const stored = storage.loadDraft();

  if (stored === undefined) {
    return [];
  }

  const { draft, dropped } = restoredDraft(stored);

  useDraftStore.getState().load(draft, []);
  void refetchExampleFiles(draft.sources);

  return dropped;
}

export function PreferencesProvider({
  storage,
  dropped,
  children,
}: {
  storage: PreferencesStorage;
  dropped: readonly string[];
  children: React.ReactNode;
}) {
  const reported = useRef(false);

  useEffect(() => {
    // oxlint-disable-next-line react-you-might-not-need-an-effect/no-event-handler -- the toaster subscribes when it mounts, so the restore message waits for the first render
    if (!reported.current && dropped.length > 0) {
      reported.current = true;
      toast.add(droppedFilesMessage(dropped));
    }
  }, [dropped]);

  useEffect(() => {
    const saver = new PreferencesSaver(storage, globalThis.window, reportSaveFailure);

    return () => {
      saver.dispose();
    };
  }, [storage]);

  return children;
}

async function refetchExampleFiles(sources: Parameters<typeof exampleFiles>[0]): Promise<void> {
  const base = exampleDataBase();

  try {
    const files = await Promise.all(
      exampleFiles(sources).map(async ({ name, data }) => inputFile(name, await fetchExampleFile(base, data))),
    );

    useDraftStore.getState().addFiles(files);
  } catch (error: unknown) {
    reportToConsole(`the example files of the saved form could not be fetched: ${errorMessage(error)}`);
    toast.add({ title: "The example files of the form could not be fetched", description: errorMessage(error) });
  }
}

function reportSaveFailure(message: string): void {
  reportToConsole(`the preferences could not be saved: ${message}`);
  toast.add({ title: "The preferences could not be saved", description: message });
}
