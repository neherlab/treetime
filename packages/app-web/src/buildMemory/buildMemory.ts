import type { WebCommand, SparseConfig } from "@neherlab/app-contracts";
import { create } from "zustand";

import type { Run } from "../store/runs";

export const MEMORY_WARNING_COMMAND = "Tree-build memory warning";

export function draftBuildsTree(command: WebCommand, config: SparseConfig): boolean {
  return command === "build" || config["build_tree"] === true;
}

export function runBuildsTree(run: Run): boolean {
  return draftBuildsTree(run.command, run.config);
}

export function showsMemoryWarning(warn: {
  buildsTree: boolean;
  preference: boolean | undefined;
  dismissed: boolean;
}): boolean {
  return warn.buildsTree && warn.preference !== false && !warn.dismissed;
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
