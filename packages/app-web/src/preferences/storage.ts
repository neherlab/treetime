import { errorMessage } from "@neherlab/app-contracts";
import * as z from "zod";

import { type Draft, draftSchema, type Preferences, preferencesSchema } from "./schema";

export const PREFERENCES_STORAGE_KEY = "treetime-preferences";

export const DRAFT_STORAGE_KEY = "treetime-draft";

export class PreferencesStorage {
  readonly #report: (message: string) => void;
  readonly #problems: StorageProblem[] = [];
  readonly #shared: Store<Preferences>;
  readonly #tab: Store<Draft>;

  constructor(
    shared: () => BrowserStorage,
    tab: () => BrowserStorage,
    report: (message: string) => void = reportToConsole,
  ) {
    this.#report = report;
    this.#shared = this.#open(shared, PREFERENCES_STORAGE_KEY, preferencesSchema, "preferences");
    this.#tab = this.#open(tab, DRAFT_STORAGE_KEY, draftSchema, "unfinished form");
  }

  problems(): readonly StorageProblem[] {
    return this.#problems;
  }

  loadPreferences(): Preferences {
    return this.#read(this.#shared) ?? {};
  }

  loadDraft(): Draft | undefined {
    return this.#read(this.#tab);
  }

  savePreferences(current: Preferences, written: Preferences): void {
    const changed = changedPreferences(current, written);

    if (Object.keys(changed).length === 0) {
      return;
    }

    const stored = this.#read(this.#shared) ?? {};

    this.#shared.storage?.setItem(PREFERENCES_STORAGE_KEY, JSON.stringify({ ...stored, ...changed }));
  }

  saveDraft(draft: Draft): void {
    this.#tab.storage?.setItem(DRAFT_STORAGE_KEY, JSON.stringify(draft));
  }

  #open<T>(storage: () => BrowserStorage, key: string, schema: z.ZodType<T>, label: string): Store<T> {
    const store: Store<T> = { storage: undefined, key, schema, label };

    try {
      store.storage = storage();
    } catch (error: unknown) {
      this.#unavailable(store, errorMessage(error));
    }

    return store;
  }

  #read<T>(store: Store<T>): T | undefined {
    const text = this.#readText(store);

    if (text === undefined) {
      return undefined;
    }

    try {
      return store.schema.parse(JSON.parse(text));
    } catch (error: unknown) {
      this.#report(
        `ignored the ${store.label} saved in this browser, which cannot be read: ${error instanceof z.ZodError ? z.prettifyError(error) : String(error)}`,
      );

      return undefined;
    }
  }

  #readText(store: Store<unknown>): string | undefined {
    try {
      return store.storage?.getItem(store.key) ?? undefined;
    } catch (error: unknown) {
      this.#unavailable(store, errorMessage(error));

      return undefined;
    }
  }

  #unavailable(store: Store<unknown>, reason: string): void {
    store.storage = undefined;
    this.#problems.push({ label: store.label, reason });
    this.#report(`this browser does not keep the ${store.label}: ${reason}`);
  }
}

export function changedPreferences(current: Preferences, written: Preferences): Preferences {
  return Object.fromEntries(
    Object.entries(current).filter(([key, value]) => !Object.is(value, written[preferenceKey(key)])),
  );
}

export type BrowserStorage = Pick<Storage, "getItem" | "setItem">;

export interface StorageProblem {
  label: string;
  reason: string;
}

export function reportToConsole(message: string): void {
  console.error(`[TreeTime] ${message}`);
}

interface Store<T> {
  storage: BrowserStorage | undefined;
  key: string;
  schema: z.ZodType<T>;
  label: string;
}

function preferenceKey(key: string): keyof Preferences {
  return preferencesSchema.keyof().parse(key);
}
