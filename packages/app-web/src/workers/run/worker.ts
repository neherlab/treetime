import { errorMessage, zErrorResponse } from "@neherlab/app-contracts";
import type { MainModule } from "@neherlab/app-wasm";

import { inputMount, mountAll, takeOutput } from "../files";
import type { EmscriptenOptions } from "../instantiate";
import { ModuleHost } from "../moduleHost";
import { connectRpc, type ModuleErrorResponse, type Rpc, type RpcPort } from "../rpc";
import { type ModuleVariant, RUN_ARGUMENTS, type RunFunctions, type RunJob, type RunPageFunctions } from "./protocol";

const SINGLE_THREADED_JOBS = 1;

class RunServer {
  readonly #host: ModuleHost<MainModule>;
  readonly #page: Rpc<RunPageFunctions, RunFunctions>;
  #jobs = SINGLE_THREADED_JOBS;

  constructor(scope: RpcPort) {
    this.#host = new ModuleHost<MainModule>((message) => {
      void this.#page.crashed(message);
    });
    this.#page = connectRpc<RunPageFunctions, RunFunctions>(
      scope,
      {
        start: async (module, variant, jobs) => this.#start(module, variant, jobs),
        run: (job) => {
          void this.#run(job);
        },
      },
      {
        arguments: RUN_ARGUMENTS,
        eventNames: ["event", "output", "done", "failed", "crashed"],
        onProtocolError: (message) => {
          this.#host.fail(message);
        },
      },
    );
  }

  async #start(module: WebAssembly.Module, variant: ModuleVariant, jobs: number): Promise<void> {
    this.#jobs = variant === "single" ? SINGLE_THREADED_JOBS : jobs;

    return this.#host.start(module, await moduleFactory(variant, this.#jobs));
  }

  async #run({ command, config, inputs }: RunJob): Promise<void> {
    try {
      await this.#host.guard(async (module) => {
        const unmount = mountAll(module, [inputMount(inputs)]);

        const outcome = await module.runCommand({ command, config, jobs: this.#jobs }, (event) => {
          void this.#page.event(event);
        });

        unmount();
        outcome.output_files.forEach((file) => {
          void this.#page.output({ path: file.path, blob: takeOutput(module, file.path) });
        });
        void this.#page.done(outcome);
      });
    } catch (error) {
      void this.#page.failed(errorResponse(error));
    }
  }
}

async function moduleFactory(
  variant: ModuleVariant,
  jobs: number,
): Promise<(options: EmscriptenOptions) => Promise<MainModule>> {
  if (variant === "single") {
    const { default: createModule } = await import("@neherlab/app-wasm");

    return createModule;
  }

  const { default: createThreadedModule } = await import("@neherlab/app-wasm/threads");

  return async (options) => {
    Object.assign(globalThis, { treetimeJobs: jobs });

    return createThreadedModule(options);
  };
}

// oxlint-disable-next-line anti-slop/no-unknown-parameters -- a failed run rejects with the error of the module or with any thrown value
function errorResponse(error: unknown): ModuleErrorResponse {
  const response = zErrorResponse.safeParse(error);

  return response.success ? response.data : { code: "internal", message: errorMessage(error), causes: [] };
}

void new RunServer(self);
