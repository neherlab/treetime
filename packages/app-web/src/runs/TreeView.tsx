import { type AuspiceDocument, errorMessage, type ResultTree } from "@neherlab/app-contracts";
import { Alert, AlertDescription, AlertTitle } from "@neherlab/design/ui/alert";
import { lazy, Suspense, type ReactNode } from "react";
import { ErrorBoundary, type FallbackProps } from "react-error-boundary";
import TreePine from "~icons/lucide/tree-pine";

import type { FigureRun } from "../auspice/downloads";
import { LoadingState } from "../components/PageShell";
import type { TreeLink } from "./TreeWorkspace";

const TreeWorkspace = lazy(async () => ({ default: (await import("./TreeWorkspace")).TreeWorkspace }));

export interface TreeData {
  document: AuspiceDocument;
  tree: ResultTree;
  run: FigureRun;
}

export function TreeView({
  data,
  colorBy,
  entropy,
  aside,
  below,
}: {
  data: TreeData;
  colorBy: string | undefined;
  entropy?: boolean | undefined;
  aside?: ((link: TreeLink) => ReactNode) | undefined;
  below?: ((link: TreeLink) => ReactNode) | undefined;
}) {
  return (
    <ErrorBoundary FallbackComponent={TreeViewLoadFailure}>
      <Suspense fallback={<LoadingState text="Loading the tree view" />}>
        <TreeWorkspace data={data} colorBy={colorBy} entropy={entropy} aside={aside} below={below} />
      </Suspense>
    </ErrorBoundary>
  );
}

export function TreeViewLoadFailure({ error }: FallbackProps) {
  return (
    <Alert variant="destructive">
      <AlertTitle>The tree view cannot be loaded</AlertTitle>
      <AlertDescription>{errorMessage(error)}</AlertDescription>
    </Alert>
  );
}

export function MissingTree() {
  return (
    <Alert>
      <TreePine aria-hidden />
      <AlertTitle>No tree view</AlertTitle>
      <AlertDescription>This run wrote no Auspice tree. The output files are listed below.</AlertDescription>
    </Alert>
  );
}

export function initialColorBy(tree: ResultTree, preferred: readonly string[]): string | undefined {
  const keys = new Set(tree.colorings.map((coloring) => coloring.key));

  return preferred.find((key) => keys.has(key));
}
