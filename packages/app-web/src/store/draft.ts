import type { SparseConfig, WebCommand } from "@neherlab/app-contracts";
import { create } from "zustand";

import type { Draft, DraftSource } from "../preferences/schema";
import type { ItemCoding } from "../settings/alignmentItems";
import type { ParkedCodings } from "../settings/partitionModes";
import { freshDraft, keptFiles, withoutDropped } from "./draftSchema";
import type { InputFile } from "./runs";

export const useDraftStore = create<DraftState & DraftActions>()((set) => ({
  draft: freshDraft("timetree"),
  files: {},
  epoch: 0,
  selections: {},
  parked: {},
  rerunOf: undefined,
  load: (draft, files, { rerunOf, parked = {} } = {}) => {
    set((state) => ({
      draft,
      files: keptFiles(draft, parked, fileMap(files)),
      epoch: state.epoch + 1,
      selections: {},
      parked,
      rerunOf,
    }));
  },
  dismissDropped: () => {
    set(({ draft }) => ({ draft: withoutDropped(draft, Object.keys(draft.dropped)) }));
  },
  update: (changes) => {
    set(({ draft }) => ({ draft: { ...draft, ...changes } }));
  },
  setConfig: (config) => {
    set(({ draft }) => ({ draft: { ...draft, config } }));
  },
  setSource: (key, source, files = []) => {
    set(({ draft, files: current, parked, selections }) => {
      const sources = Object.fromEntries(Object.entries(draft.sources).filter(([name]) => name !== key));

      const next = withoutDropped(
        { ...draft, sources: source === undefined ? sources : { ...sources, [key]: source } },
        [key],
      );

      return {
        draft: next,
        files: keptFiles(next, parked, { ...current, ...fileMap(files) }),
        selections: Object.fromEntries(Object.entries(selections).filter(([name]) => name !== key)),
      };
    });
  },
  assignInputs: (changes, keys, files) => {
    set((state) => {
      const draft = withoutDropped({ ...state.draft, ...changes }, keys);

      return {
        draft,
        files: keptFiles(draft, state.parked, { ...state.files, ...fileMap(files) }),
        epoch: state.epoch + 1,
        selections: Object.fromEntries(Object.entries(state.selections).filter(([name]) => !keys.includes(name))),
      };
    });
  },
  addFiles: (files) => {
    set((state) => ({ files: keptFiles(state.draft, state.parked, { ...state.files, ...fileMap(files) }) }));
  },
  claimSelections: (keys, selection) => {
    set(({ selections }) => ({
      selections: { ...selections, ...Object.fromEntries(keys.map((key) => [key, selection])) },
    }));
  },
  park: (key, coding) => {
    set(({ parked }) => ({ parked: { ...parked, [key]: coding } }));
  },
  reset: (command) => {
    set((state) => ({
      draft: freshDraft(command),
      files: {},
      epoch: state.epoch + 1,
      selections: {},
      parked: {},
      rerunOf: undefined,
    }));
  },
}));

export function draftInputFiles(files: Readonly<Record<string, InputFile>>): InputFile[] {
  return Object.values(files).toSorted((a, b) => a.name.localeCompare(b.name));
}

export interface RerunOrigin {
  title: string;
  command: WebCommand;
}

interface DraftState {
  draft: Draft;
  files: Readonly<Record<string, InputFile>>;
  epoch: number;
  selections: Readonly<Record<string, symbol>>;
  parked: Readonly<Record<string, ItemCoding>>;
  rerunOf: RerunOrigin | undefined;
}

interface DraftActions {
  load: (draft: Draft, files: readonly InputFile[], origin?: { rerunOf?: RerunOrigin; parked?: ParkedCodings }) => void;
  dismissDropped: () => void;
  update: (changes: Partial<Pick<Draft, "view" | "search" | "changed_only" | "code_format">>) => void;
  setConfig: (config: SparseConfig) => void;
  setSource: (key: string, source: DraftSource | undefined, files?: readonly InputFile[]) => void;
  assignInputs: (
    changes: Pick<Draft, "config" | "sources">,
    keys: readonly string[],
    files: readonly InputFile[],
  ) => void;
  addFiles: (files: readonly InputFile[]) => void;
  claimSelections: (keys: readonly string[], selection: symbol) => void;
  park: (key: string, coding: ItemCoding) => void;
  reset: (command: WebCommand) => void;
}

function fileMap(files: readonly InputFile[]): Record<string, InputFile> {
  return Object.fromEntries(files.map((file) => [file.name, file]));
}
