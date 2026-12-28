import { errorMessage } from "@neherlab/app-contracts";
import { Debouncer } from "@tanstack/react-pacer";

import { useDraftStore } from "../store/draft";
import { usePreferencesStore } from "../store/preferences";
import type { Preferences } from "./schema";
import type { PreferencesStorage } from "./storage";

const SAVE_DELAY_MS = 300;

export class PreferencesSaver {
  readonly #storage: PreferencesStorage;
  readonly #target: PageEvents;
  readonly #onError: (message: string) => void;
  readonly #debouncer: Debouncer<() => void>;
  readonly #unsubscribe: ReadonlyArray<() => void>;
  #written: Preferences;

  constructor(storage: PreferencesStorage, target: PageEvents, onError: (message: string) => void) {
    this.#storage = storage;
    this.#target = target;
    this.#onError = onError;
    this.#written = usePreferencesStore.getState().preferences;
    this.#debouncer = new Debouncer(
      () => {
        this.#save();
      },
      { wait: SAVE_DELAY_MS },
    );
    this.#unsubscribe = [usePreferencesStore.subscribe(this.#changed), useDraftStore.subscribe(this.#changed)];
    this.#target.addEventListener("pagehide", this.#flush);
  }

  dispose(): void {
    this.#target.removeEventListener("pagehide", this.#flush);
    this.#unsubscribe.forEach((unsubscribe) => {
      unsubscribe();
    });
    this.#flush();
  }

  readonly #changed = (): void => {
    this.#debouncer.maybeExecute();
  };

  readonly #flush = (): void => {
    this.#debouncer.flush();
  };

  #save(): void {
    const { preferences } = usePreferencesStore.getState();

    try {
      this.#storage.savePreferences(preferences, this.#written);
      this.#written = preferences;
    } catch (error: unknown) {
      this.#onError(errorMessage(error));
    }

    try {
      this.#storage.saveDraft(useDraftStore.getState().draft);
    } catch (error: unknown) {
      this.#onError(errorMessage(error));
    }
  }
}

export interface PageEvents {
  addEventListener(type: "pagehide", listener: () => void): void;
  removeEventListener(type: "pagehide", listener: () => void): void;
}
