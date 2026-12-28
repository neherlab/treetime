import type {
  ConfigCode,
  ErrorCode,
  JobEvent,
  OutputAlignment,
  OutputSelection,
  SparseConfig,
  WebCommand,
} from "@neherlab/app-contracts";
import { hashKey } from "@tanstack/react-query";
import { DateTime } from "luxon";
import { create } from "zustand";

import type { DraftSource } from "../preferences/schema";
import type { ParkedCodings } from "../settings/partitionModes";

export type RunStatus = "running" | "succeeded" | "failed" | "cancelled";

export function newRun(start: RunStart, id: string, now: DateTime): Run {
  return {
    ...start,
    id,
    title: `Run ${now.toFormat("d LLL yyyy, HH:mm:ss")}`,
    createdAt: now.toISO() ?? "",
    finishedAt: undefined,
    pinned: false,
    duplicateKey: duplicateKey(start),
    status: "running",
    events: [],
    outputs: [],
    failure: undefined,
    handle: undefined,
  };
}

export function inputFile(name: string, blob: Blob): InputFile {
  return { name, id: crypto.randomUUID(), blob };
}

export function duplicateKey({ command, config, inputs }: Pick<Run, "command" | "config" | "inputs">): string {
  return hashKey([command, config, inputIds(inputs)]);
}

export function inputIds(inputs: readonly InputFile[]): Record<string, string> {
  return Object.fromEntries(inputs.map(({ name, id }) => [name, id]));
}

export function settled(run: Run, end: RunEnd, now: DateTime): Run {
  if (run.status !== "running") {
    return run;
  }

  return {
    ...run,
    ...end,
    finishedAt: now.toISO() ?? undefined,
    outputs: end.status === "succeeded" ? end.outputs : [],
    failure: end.status === "failed" ? end.failure : undefined,
    handle: undefined,
  };
}

export function withEvent(run: Run, event: JobEvent, now: DateTime): Run {
  if (run.status !== "running") {
    return run;
  }

  return { ...run, events: [...run.events, { ...event, seq: run.events.length, time: now.toISO() ?? "" }] };
}

export function runDurationSeconds({
  createdAt,
  finishedAt,
}: Pick<Run, "createdAt" | "finishedAt">): number | undefined {
  return finishedAt === undefined
    ? undefined
    : DateTime.fromISO(finishedAt).diff(DateTime.fromISO(createdAt), "seconds").seconds;
}

export function listedRuns(runs: Readonly<Record<string, Run>>): Run[] {
  return Object.values(runs).toSorted((a, b) => b.createdAt.localeCompare(a.createdAt));
}

export function duplicateOf(runs: Readonly<Record<string, Run>>, key: string): Run | undefined {
  return listedRuns(runs).find((run) => run.duplicateKey === key && run.status === "succeeded");
}

export const useRunStore = create<RunState & RunActions>()((set, get) => ({
  runs: {},
  start: (start, launch) => {
    const run = newRun(start, crypto.randomUUID(), DateTime.now());

    set(({ runs }) => ({ runs: { ...runs, [run.id]: run } }));

    const handle = launch(run.id);

    set(({ runs }) => {
      const current = runs[run.id];

      return current?.status === "running" ? { runs: { ...runs, [run.id]: { ...current, handle } } } : {};
    });

    if (get().runs[run.id]?.status !== "running") {
      handle.stop();
    }

    return run.id;
  },
  rename: (id, title) => {
    update(set, id, (run) => ({ ...run, title }));
  },
  setPinned: (id, pinned) => {
    update(set, id, (run) => ({ ...run, pinned }));
  },
  stop: (id) => {
    const handle = get().runs[id]?.handle;

    update(set, id, (run) => settled(run, { status: "cancelled" }, DateTime.now()));
    handle?.stop();
  },
  appendEvent: (id, event) => {
    update(set, id, (run) => withEvent(run, event, DateTime.now()));
  },
  succeed: (id, outputs) => {
    update(set, id, (run) => settled(run, { status: "succeeded", outputs }, DateTime.now()));
  },
  fail: (id, failure) => {
    update(set, id, (run) => settled(run, { status: "failed", failure }, DateTime.now()));
  },
}));

export interface Run {
  id: string;
  title: string;
  createdAt: string;
  finishedAt: string | undefined;
  pinned: boolean;
  command: WebCommand;
  config: SparseConfig;
  code: ConfigCode;
  duplicateKey: string;
  changedSettings: readonly string[];
  status: RunStatus;
  events: readonly RunEvent[];
  inputs: readonly InputFile[];
  sources: Readonly<Record<string, DraftSource>>;
  parked: ParkedCodings;
  outputs: readonly OutputBlob[];
  failure: RunFailure | undefined;
  handle: RunHandle | undefined;
}

export type RunStart = Pick<Run, "command" | "config" | "code" | "changedSettings" | "inputs" | "sources" | "parked">;

export type RunEvent = JobEvent & { seq: number; time: string };

export interface InputFile {
  name: string;
  id: string;
  blob: Blob;
}

export interface OutputBlob {
  path: string;
  kind: OutputSelection;
  description: string;
  alignment?: OutputAlignment | undefined;
  blob: Blob;
}

export interface RunFailure {
  code: ErrorCode | undefined;
  message: string;
  causes: readonly string[];
}

export type RunEnd =
  | { status: "succeeded"; outputs: readonly OutputBlob[] }
  | { status: "failed"; failure: RunFailure }
  | { status: "cancelled" };

export interface RunHandle {
  stop(): void;
}

interface RunState {
  runs: Readonly<Record<string, Run>>;
}

interface RunActions {
  start: (start: RunStart, launch: (id: string) => RunHandle) => string;
  rename: (id: string, title: string) => void;
  setPinned: (id: string, pinned: boolean) => void;
  stop: (id: string) => void;
  appendEvent: (id: string, event: JobEvent) => void;
  succeed: (id: string, outputs: readonly OutputBlob[]) => void;
  fail: (id: string, failure: RunFailure) => void;
}

type SetRuns = (update: (state: RunState) => Partial<RunState>) => void;

function update(set: SetRuns, id: string, change: (run: Run) => Run): void {
  set(({ runs }) => {
    const run = runs[id];

    if (run === undefined) {
      return {};
    }

    const changed = change(run);

    return changed === run ? {} : { runs: { ...runs, [id]: changed } };
  });
}
