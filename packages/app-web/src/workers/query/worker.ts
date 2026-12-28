import createModule, { type MainModule } from "@neherlab/app-wasm";

import { inputMount, type ModuleFiles, type Mount, outputMount, withMounted } from "../files";
import { ModuleHost } from "../moduleHost";
import { connectRpc, type RpcPort } from "../rpc";
import {
  type ComparedRunFiles,
  QUERY_ARGUMENTS,
  type QueryFunctions,
  type QueryPageFunctions,
  type RunFiles,
} from "./protocol";

const scope: RpcPort = self;

const host = new ModuleHost<MainModule>((message) => {
  void page.crashed(message);
});

const functions: QueryFunctions = {
  start: (module) => host.start(module, createModule),
  checkConfig: (request) => host.guard((module) => module.checkConfig(request)),
  checkInputs: (request, inputs) =>
    host.guard((module) => withMounted(files(module), [inputMount(inputs)], () => module.checkInputs(request))),
  runResults: (run) =>
    host.guard((module) => {
      const [mount, finished] = mountedRun(0, run);

      return withMounted(files(module), [mount], () => module.runResults(finished));
    }),
  compareRuns: (first, second) =>
    host.guard((module) => {
      const [firstMounts, firstRun] = comparedRun(0, first);
      const [secondMounts, secondRun] = comparedRun(1, second);

      return withMounted(files(module), [...firstMounts, ...secondMounts], () =>
        module.compareRuns({ first: firstRun, second: secondRun }),
      );
    }),
  cladeInRuns: ({ run, node, others }) =>
    host.guard((module) => {
      const [mount, finished] = mountedRun(0, run);
      const mountedOthers = others.map((other, index) => ({ other, mounted: mountedRun(index + 1, other.run) }));

      return withMounted(files(module), [mount, ...mountedOthers.map(({ mounted: [otherMount] }) => otherMount)], () =>
        module.cladeInRuns({
          run: finished,
          node,
          others: mountedOthers.map(({ other: { id, title }, mounted: [, otherRun] }) => ({
            id,
            title,
            run: otherRun,
          })),
        }),
      );
    }),
  versionInfo: () => host.guard((module) => module.versionInfo()),
};

const page = connectRpc<QueryPageFunctions, QueryFunctions>(scope, functions, {
  arguments: QUERY_ARGUMENTS,
  eventNames: ["crashed"],
  onProtocolError: (message) => {
    host.fail(message);
  },
});

function files(module: MainModule): ModuleFiles {
  return module;
}

function mountedRun(index: number, { command, config, outputs }: RunFiles): [Mount, FinishedRunArgument] {
  const mount = outputMount(index, outputs);

  return [mount, { command, config, folder: mount.folder }];
}

function comparedRun(index: number, { outputs, ...run }: ComparedRunFiles): [Mount[], ComparedRunArgument] {
  if (outputs === undefined) {
    return [[], run];
  }

  const mount = outputMount(index, outputs);

  return [[mount], { ...run, folder: mount.folder }];
}

type FinishedRunArgument = Parameters<MainModule["runResults"]>[0];

type ComparedRunArgument = Parameters<MainModule["compareRuns"]>[0]["first"];
