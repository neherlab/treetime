import type { JsonValue, UiDraft, UiDraftSource } from "@neherlab/app-contracts";

import { ANNOTATION_SLOT } from "../settings/alignmentItems";
import { settingPaths, slotPaths } from "../settings/inputs";
import { type ParkedCodings, parkedAnnotationPaths } from "../settings/partitionModes";

export interface StoredFile {
  name: string;
  path: string;
  size: number;
}

export function filesForSetting<T>(files: readonly T[], list: boolean): T[] {
  return list ? [...files] : files.slice(0, 1);
}

export async function storeInOrder<T>(
  files: readonly T[],
  store: (file: T) => Promise<StoredFile>,
  discard: (stored: readonly StoredFile[]) => void,
): Promise<StoredFile[]> {
  const stored: StoredFile[] = [];

  try {
    for (const file of files) {
      stored.push(await store(file));
    }
  } catch (error) {
    discard(stored);
    throw error;
  }

  return stored;
}

export function releasedPaths(previous: JsonValue | undefined, next: JsonValue | undefined): string[] {
  const kept = new Set(settingPaths(next));

  return settingPaths(previous).filter((path) => !kept.has(path));
}

export function draftUploadPaths(
  { config, sources, upload_run_id }: Pick<UiDraft, "config" | "sources" | "upload_run_id">,
  parked: ParkedCodings,
  keys?: ReadonlySet<string>,
): string[] {
  const paths = Object.entries(sources).flatMap(([key, source]) =>
    upload_run_id !== undefined &&
    source.origin === "upload" &&
    source.run_id === upload_run_id &&
    (keys === undefined || keys.has(key))
      ? usedPaths(config, parked, key)
      : [],
  );

  return [...new Set(paths)];
}

export function releasedUploads(previous: DraftUploads, next: DraftUploads): string[] {
  const kept = new Set([
    ...Object.keys(next.draft.sources).flatMap((key) => slotPaths(next.draft.config, key)),
    ...parkedAnnotationPaths(next.draft.config, next.parked),
  ]);

  return draftUploadPaths(previous.draft, previous.parked).filter((path) => !kept.has(path));
}

export interface DraftUploads {
  draft: Pick<UiDraft, "config" | "sources" | "upload_run_id">;
  parked: ParkedCodings;
}

export function storedValue(stored: readonly StoredFile[], list: boolean): JsonValue | undefined {
  const paths = stored.map((file) => file.path);

  if (paths.length === 0) {
    return undefined;
  }

  return list ? paths : paths[0];
}

export function storedSource(stored: readonly StoredFile[]): Pick<UiDraftSource, "label" | "size"> {
  return {
    label: stored.map((file) => file.name).join(", "),
    size: stored.reduce((total, file) => total + file.size, 0),
  };
}

function usedPaths(config: UiDraft["config"], parked: ParkedCodings, key: string): string[] {
  return key === ANNOTATION_SLOT
    ? [...slotPaths(config, key), ...parkedAnnotationPaths(config, parked)]
    : slotPaths(config, key);
}
