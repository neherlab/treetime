import { type BrowserStorage, DRAFT_STORAGE_KEY, PREFERENCES_STORAGE_KEY, PreferencesStorage } from "../storage";

describe("preferences storage", () => {
  test("a store whose access throws leaves the other store readable", () => {
    const storage = new PreferencesStorage(denied, () => memory({ [DRAFT_STORAGE_KEY]: JSON.stringify(DRAFT) }), quiet);

    expect([storage.loadPreferences(), storage.loadDraft()?.command, storage.problems().length]).toStrictEqual([
      {},
      "clock",
      1,
    ]);
  });

  test("a store whose read throws gives no stored value", () => {
    const storage = new PreferencesStorage(
      () => ({ getItem: fail, setItem: fail }),
      () => memory({}),
      quiet,
    );

    expect([storage.loadPreferences(), storage.loadDraft(), storage.problems().length]).toStrictEqual([
      {},
      undefined,
      1,
    ]);
  });

  test("working stores report no problem and return their values", () => {
    const storage = new PreferencesStorage(
      () => memory({ [PREFERENCES_STORAGE_KEY]: JSON.stringify({ sidebar_width: 300 }) }),
      () => memory({}),
      quiet,
    );

    expect([storage.loadPreferences(), storage.problems()]).toStrictEqual([{ sidebar_width: 300 }, []]);
  });
});

const DRAFT = {
  command: "clock",
  config: {},
  sources: {},
  dropped: {},
  view: "main",
  search: "",
  changed_only: false,
  code_format: "cli",
};

function denied(): BrowserStorage {
  throw new DOMException("The operation is insecure.", "SecurityError");
}

function fail(): never {
  throw new DOMException("The operation is insecure.", "SecurityError");
}

function memory(items: Record<string, string>): BrowserStorage {
  const stored = new Map(Object.entries(items));

  return {
    getItem: (key) => stored.get(key) ?? null,
    setItem: (key, value) => {
      stored.set(key, value);
    },
  };
}

function quiet(): void {}
