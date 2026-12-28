import { errorMessage } from "@neherlab/app-contracts";
import { toast } from "@neherlab/design/ui/toast";
import { useEffect, useRef } from "react";

import { fetchExampleFile } from "../analysis/exampleData";
import { exampleDataBase } from "../analysis/useExampleData";
import { useDraftStore } from "../store/draft";
import { exampleFiles, restoredDraft } from "../store/draftSchema";
import { usePreferencesStore } from "../store/preferences";
import { inputFile } from "../store/runs";
import { reportToConsole, type PreferencesStorage } from "./storage";
import { PreferencesSaver } from "./sync";

export function restorePreferences(storage: PreferencesStorage): void {
  usePreferencesStore.getState().load(storage.loadPreferences());

  const stored = storage.loadDraft();

  if (stored === undefined) {
    return;
  }

  const draft = restoredDraft(stored);

  useDraftStore.getState().load(draft, []);
  void refetchExampleFiles(draft.sources);
}

export function PreferencesProvider({ storage, children }: { storage: PreferencesStorage; children: React.ReactNode }) {
  const reported = useRef<PreferencesStorage | undefined>(undefined);

  useEffect(() => {
    if (reported.current === storage) {
      return;
    }

    reported.current = storage;

    for (const problem of storage.problems()) {
      toast.add({ title: "The preferences cannot be kept in this browser", description: problem });
    }
  }, [storage]);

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
