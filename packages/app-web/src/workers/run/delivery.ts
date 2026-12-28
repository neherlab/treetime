import type { OutputFile } from "@neherlab/app-contracts";

import type { OutputBlob } from "../../store/runs";
import type { DeliveredFile } from "./protocol";

export function deliveredOutputs(
  files: readonly OutputFile[],
  delivered: readonly DeliveredFile[],
): { outputs: OutputBlob[] } | { problem: string } {
  const blobs = new Map(delivered.map(({ path, blob }) => [path, blob]));
  const named = new Set(files.map(({ path }) => path));

  const problems = [
    listed(
      "missing",
      files.filter(({ path }) => !blobs.has(path)),
    ),
    listed(
      "not named by the run",
      delivered.filter(({ path }) => !named.has(path)),
    ),
    listed(
      "sent twice",
      delivered.filter(({ path }, index) => delivered.findIndex((other) => other.path === path) !== index),
    ),
  ].filter((problem) => problem !== undefined);

  if (problems.length > 0) {
    return {
      problem: `the run worker sent ${String(delivered.length)} files for the ${String(files.length)} output files of the run (${problems.join("; ")})`,
    };
  }

  return { outputs: files.flatMap((file) => blobOutput(file, blobs.get(file.path))) };
}

function listed(label: string, files: ReadonlyArray<{ path: string }>): string | undefined {
  return files.length === 0 ? undefined : `${label}: ${files.map(({ path }) => path).join(", ")}`;
}

function blobOutput(file: OutputFile, blob: Blob | undefined): OutputBlob[] {
  return blob === undefined ? [] : [{ ...file, blob }];
}
