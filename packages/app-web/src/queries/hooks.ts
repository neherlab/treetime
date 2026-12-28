import type {
  CheckConfigRequest,
  CheckConfigResponse,
  CheckInputsRequest,
  CladeInRuns,
  InputFacts,
  RunComparison,
  RunView,
  VersionInfo,
} from "@neherlab/app-contracts";
import {
  keepPreviousData,
  type QueryClient,
  queryOptions,
  useQuery,
  useQueryClient,
  type UseQueryResult,
} from "@tanstack/react-query";

import { inputIds, type InputFile, type OutputBlob, type Run } from "../store/runs";
import { useWorkers } from "../workers/context";
import type { NamedBlob } from "../workers/files";
import type { QueryWorker } from "../workers/query/client";
import type { RunFiles } from "../workers/query/protocol";

export const QUERY_DEFAULTS = { retry: false, staleTime: Infinity } as const;

export function useVersionInfo(): UseQueryResult<VersionInfo> {
  const { query } = useWorkers();

  return useQuery(
    queryOptions({ ...QUERY_DEFAULTS, queryKey: ["versionInfo"], queryFn: async () => query.call("versionInfo") }),
  );
}

export function useConfigCheck(request: CheckConfigRequest | undefined): UseQueryResult<CheckConfigResponse> {
  const { query } = useWorkers();

  return useQuery({ ...configCheckOptions(query, request), placeholderData: keepPreviousData });
}

export function useInputFacts(
  request: CheckInputsRequest | undefined,
  inputs: readonly InputFile[],
): UseQueryResult<InputFacts> {
  const { query } = useWorkers();

  return useQuery({ ...inputFactsOptions(query, request, inputs), placeholderData: keepPreviousData });
}

export function configCheckOptions(query: QueryWorker, request: CheckConfigRequest | undefined) {
  return queryOptions({
    ...QUERY_DEFAULTS,
    queryKey: ["checkConfig", request],
    queryFn: async () => query.call("checkConfig", required(request)),
    enabled: request !== undefined,
  });
}

export function inputFactsOptions(
  query: QueryWorker,
  request: CheckInputsRequest | undefined,
  inputs: readonly InputFile[],
) {
  return queryOptions({
    ...QUERY_DEFAULTS,
    queryKey: ["checkInputs", request, inputIds(inputs)],
    queryFn: async () => query.call("checkInputs", required(request), namedInputs(inputs)),
    enabled: request !== undefined,
  });
}

export function useRunView(run: Run | undefined, read = true): UseQueryResult<RunView> {
  const { query } = useWorkers();

  return useQuery(runViewOptions(query, run, read));
}

export function useRunComparison(first: Run | undefined, second: Run | undefined): UseQueryResult<RunComparison> {
  const { query } = useWorkers();
  const queryClient = useQueryClient();

  return useQuery(
    queryOptions({
      ...QUERY_DEFAULTS,
      queryKey: ["compareRuns", first?.id, first?.status, second?.id, second?.status],
      queryFn: async () => {
        const comparison = await query.call("compareRuns", comparedRun(required(first)), comparedRun(required(second)));

        seedRunView(queryClient, query, first, comparison.first);
        seedRunView(queryClient, query, second, comparison.second);

        return comparison;
      },
      enabled: first !== undefined && second !== undefined && first.status !== "running" && second.status !== "running",
    }),
  );
}

export function useCladeInRuns(
  run: Run | undefined,
  node: string | undefined,
  others: readonly Run[],
): UseQueryResult<CladeInRuns> {
  const { query } = useWorkers();

  return useQuery(
    queryOptions({
      ...QUERY_DEFAULTS,
      queryKey: ["cladeInRuns", run?.id, node, others.map(({ id }) => id)],
      queryFn: async () =>
        query.call("cladeInRuns", {
          run: runFiles(required(run)),
          node: required(node),
          others: others.map((other) => ({ id: other.id, title: other.title, run: runFiles(other) })),
        }),
      enabled: run?.status === "succeeded" && node !== undefined,
    }),
  );
}

export function namedInputs(inputs: readonly InputFile[]): NamedBlob[] {
  return inputs.map(({ name, blob }) => ({ name, blob }));
}

function seedRunView(
  queryClient: QueryClient,
  query: QueryWorker,
  run: Run | undefined,
  view: RunView | undefined,
): void {
  if (run !== undefined && view !== undefined) {
    queryClient.setQueryData(runViewOptions(query, run).queryKey, view);
  }
}

function runViewOptions(query: QueryWorker, run: Run | undefined, read = true) {
  return queryOptions({
    ...QUERY_DEFAULTS,
    queryKey: ["runResults", run?.id],
    queryFn: async () => query.call("runResults", runFiles(required(run))),
    enabled: read && run?.status === "succeeded",
  });
}

function runFiles({ command, config, outputs }: Run): RunFiles {
  return { command, config, outputs: namedOutputs(outputs) };
}

function comparedRun(run: Run) {
  return {
    command: run.command,
    config: run.config,
    inputs: inputIds(run.inputs),
    duplicate_key: run.duplicateKey,
    outputs: run.status === "succeeded" ? namedOutputs(run.outputs) : undefined,
  };
}

function namedOutputs(outputs: readonly OutputBlob[]): NamedBlob[] {
  return outputs.map(({ path, blob }) => ({ name: path, blob }));
}

function required<T>(value: T | undefined): T {
  if (value === undefined) {
    throw new Error("the query ran before its arguments were known");
  }

  return value;
}
