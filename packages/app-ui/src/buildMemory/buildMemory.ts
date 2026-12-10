import type { AppCommand, RunRecord, SparseConfig } from "@neherlab/app-contracts";
import { create } from "zustand";

export const MEMORY_WARNING_COMMAND = "Tree-build memory warning";

export function draftBuildsTree(command: AppCommand, config: SparseConfig): boolean {
  return command === "build" || config["build_tree"] === true;
}

export function runBuildsTree(record: RunRecord): boolean {
  return record.command === "build" || ("build_tree" in record.config && record.config.build_tree);
}

export function showsMemoryWarning(warn: {
  inBrowser: boolean;
  buildsTree: boolean;
  preference: boolean | undefined;
  dismissed: boolean;
}): boolean {
  return warn.inBrowser && warn.buildsTree && warn.preference !== false && !warn.dismissed;
}

export const useDismissedMemoryWarnings = create<DismissedState>()((set) => ({
  scopes: new Set(),
  dismiss: (scope) => {
    set(({ scopes }) => ({ scopes: new Set(scopes).add(scope) }));
  },
}));

interface DismissedState {
  scopes: ReadonlySet<string>;
  dismiss: (scope: string) => void;
}
