import { errorMessage } from "@neherlab/app-contracts";
import { toast } from "@neherlab/design/ui/toast";
import { useEffect } from "react";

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
  useEffect(() => {
    storage.problems().forEach(({ label, reason }, index) => {
      toast.add({
        id: `preferences-storage-${String(index)}`,
        title: `This browser does not keep the ${label}`,
        description: `Changes last until this tab closes. ${reason}`,
      });
    });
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
    const restored = await Promise.all(
      exampleFiles(sources).map(async ({ name, data }) => ({
        name,
        data,
        file: inputFile(name, await fetchExampleFile(base, data)),
      })),
    );

    useDraftStore.getState().restoreExampleFiles(restored);
  } catch (error: unknown) {
    reportToConsole(`the example files of the saved form could not be fetched: ${errorMessage(error)}`);
    toast.add({ title: "The example files of the form could not be fetched", description: errorMessage(error) });
  }
}

function reportSaveFailure(message: string): void {
  reportToConsole(`the preferences could not be saved: ${message}`);
  toast.add({ title: "The preferences could not be saved", description: message });
}
