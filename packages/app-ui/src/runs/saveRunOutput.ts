import { runsArchive, runsFile, type ApiClient } from "@neherlab/app-contracts/client";


const OBJECT_URL_LIFETIME_MS = 40_000;

export interface RunOutput {
  id: string;
  path?: string;
  name: string;
}

export interface SaveTarget {
  client: ApiClient;
  download: (url: string, name: string) => void;
  objectUrls: ObjectUrls;
  setTimer: (callback: () => void, delayMs: number) => void;
}

export interface ObjectUrls {
  createObjectURL(blob: Blob): string;
  revokeObjectURL(url: string): void;
}

export async function saveRunOutput(
  { client, download, objectUrls, setTimer }: SaveTarget,
  { id, path, name }: RunOutput,
): Promise<void> {
  const { data } =
    path === undefined
      ? await runsArchive({ client, path: { id }, parseAs: "blob", throwOnError: true })
      : await runsFile({ client, path: { id }, query: { path }, parseAs: "blob", throwOnError: true });

  const url = objectUrls.createObjectURL(data);

  try {
    download(url, name);
  } finally {
    setTimer(() => {
      objectUrls.revokeObjectURL(url);
    }, OBJECT_URL_LIFETIME_MS);
  }
}

export function downloadUrl(url: string, name: string): void {
  const anchor = document.createElement("a");

  anchor.href = url;
  anchor.download = name;
  document.body.append(anchor);
  anchor.click();
  anchor.remove();
}

export function setBrowserTimer(callback: () => void, delayMs: number): void {
  globalThis.setTimeout(callback, delayMs);
}
