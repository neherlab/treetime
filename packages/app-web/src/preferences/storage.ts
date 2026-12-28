import * as z from "zod";

import { type Draft, draftSchema, type Preferences, preferencesSchema } from "./schema";

export const PREFERENCES_STORAGE_KEY = "treetime-preferences";

export const DRAFT_STORAGE_KEY = "treetime-draft";

export class PreferencesStorage {
  readonly #shared: BrowserStorage;
  readonly #tab: BrowserStorage;
  readonly #reportInvalid: (message: string) => void;

  constructor(shared: BrowserStorage, tab: BrowserStorage, reportInvalid: (message: string) => void = reportToConsole) {
    this.#shared = shared;
    this.#tab = tab;
    this.#reportInvalid = reportInvalid;
  }

  loadPreferences(): Preferences {
    return this.#read(this.#shared, PREFERENCES_STORAGE_KEY, preferencesSchema, "preferences") ?? {};
  }

  loadDraft(): Draft | undefined {
    return this.#read(this.#tab, DRAFT_STORAGE_KEY, draftSchema, "unfinished form");
  }

  savePreferences(current: Preferences, written: Preferences): void {
    const changed = changedPreferences(current, written);

    if (Object.keys(changed).length === 0) {
      return;
    }

    const stored = this.#read(this.#shared, PREFERENCES_STORAGE_KEY, preferencesSchema, "preferences") ?? {};

    this.#shared.setItem(PREFERENCES_STORAGE_KEY, JSON.stringify({ ...stored, ...changed }));
  }

  saveDraft(draft: Draft): void {
    this.#tab.setItem(DRAFT_STORAGE_KEY, JSON.stringify(draft));
  }

  #read<T>(storage: BrowserStorage, key: string, schema: z.ZodType<T>, label: string): T | undefined {
    const text = storage.getItem(key);

    if (text === null) {
      return undefined;
    }

    try {
      return schema.parse(JSON.parse(text));
    } catch (error: unknown) {
      this.#reportInvalid(
        `ignored the ${label} saved in this browser, which cannot be read: ${error instanceof z.ZodError ? z.prettifyError(error) : String(error)}`,
      );

      return undefined;
    }
  }
}

export function changedPreferences(current: Preferences, written: Preferences): Preferences {
  return Object.fromEntries(
    Object.entries(current).filter(([key, value]) => !Object.is(value, written[preferenceKey(key)])),
  );
}

export type BrowserStorage = Pick<Storage, "getItem" | "setItem">;

export function reportToConsole(message: string): void {
  console.error(`[TreeTime] ${message}`);
}

function preferenceKey(key: string): keyof Preferences {
  return preferencesSchema.keyof().parse(key);
}
