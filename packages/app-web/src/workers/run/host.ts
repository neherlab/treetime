import { type CommandOutcome, errorMessage, type JobEvent } from "@neherlab/app-contracts";

import { formatBytes } from "../../format";
import type { OutputBlob, RunFailure, RunHandle } from "../../store/runs";
import { connectRpc, type WorkerPort, type ModuleErrorResponse, type Rpc } from "../rpc";
import { deliveredOutputs } from "./delivery";
import {
  type DeliveredFile,
  type ModuleVariant,
  RUN_PAGE_ARGUMENTS,
  type RunFunctions,
  type RunJob,
  type RunPageFunctions,
} from "./protocol";

export const RUN_START_TIMEOUT_MS = 60_000;

const FAILED_ALLOCATION = /memory allocation of (?<bytes>\d+) bytes failed/u;

export class RunHost {
  readonly #startWorker: () => WorkerPort;
  readonly #modules: RunModules;
  readonly #jobs: number;
  readonly #startTimeoutMs: number;
  #threadedFailed = false;

  constructor(options: {
    startWorker: () => WorkerPort;
    modules: RunModules;
    jobs: number;
    startTimeoutMs?: number | undefined;
  }) {
    this.#startWorker = options.startWorker;
    this.#modules = options.modules;
    this.#jobs = options.jobs;
    this.#startTimeoutMs = options.startTimeoutMs ?? RUN_START_TIMEOUT_MS;
  }

  launch(job: RunJob, report: RunReport): RunHandle {
    const run = new LaunchedRun(job, report);

    this.#attempt(run, this.#modules.threaded === undefined || this.#threadedFailed ? "single" : "threaded");

    return { stop: () => run.stop() };
  }

  #attempt(run: LaunchedRun, variant: ModuleVariant): void {
    void this.#load(run, run.begin(variant));
  }

  async #load(run: LaunchedRun, attempt: Attempt): Promise<void> {
    let module: WebAssembly.Module;

    try {
      module = await ((attempt.variant === "threaded" ? this.#modules.threaded : undefined) ?? this.#modules.single)();
    } catch (error) {
      if (!run.isStarting(attempt)) {
        return;
      }

      attempt.stop();

      if (attempt.variant === "threaded") {
        console.warn(
          `[TreeTime] the threaded module could not be loaded; this run uses one thread: ${errorMessage(error)}`,
        );
        this.#attempt(run, "single");
      } else {
        run.fail(attempt, {
          code: "internal",
          message: `the WebAssembly module could not be loaded: ${errorMessage(error)}`,
          causes: [],
        });
      }

      return;
    }

    if (run.isStarting(attempt)) {
      this.#launchWorker(run, attempt, module);
    }
  }

  #launchWorker(run: LaunchedRun, attempt: Attempt, module: WebAssembly.Module): void {
    let worker: WorkerPort;

    try {
      worker = this.#startWorker();
    } catch (error) {
      this.#startFailed(run, attempt, errorMessage(error));

      return;
    }

    const lost = (message: string): void => {
      if (run.isStarting(attempt)) {
        this.#startFailed(run, attempt, message);
      } else {
        run.fail(attempt, stoppedRunFailure(message));
      }
    };

    const rpc = connectRpc<RunFunctions, RunPageFunctions>(
      worker,
      {
        event: (event) => {
          run.event(attempt, event);
        },
        output: (file) => {
          run.output(attempt, file);
        },
        done: (outcome) => {
          run.succeed(attempt, outcome);
        },
        failed: (error) => {
          run.fail(attempt, error);
        },
        crashed: lost,
      },
      {
        arguments: RUN_PAGE_ARGUMENTS,
        eventNames: ["run"],
        onProtocolError: (message) => {
          lost(`protocol error: ${message}`);
        },
      },
    );

    worker.addEventListener("error", (event) => {
      event.preventDefault();
      lost(event.message === "" ? "the run worker stopped with an error" : event.message);
    });

    const timer = setTimeout(() => {
      this.#startFailed(run, attempt, `the run worker did not start within ${String(this.#startTimeoutMs / 1000)} s`);
    }, this.#startTimeoutMs);

    attempt.connect(worker, rpc, timer);
    void this.#start(run, attempt, rpc, module);
  }

  async #start(
    run: LaunchedRun,
    attempt: Attempt,
    rpc: Rpc<RunFunctions, RunPageFunctions>,
    module: WebAssembly.Module,
  ): Promise<void> {
    try {
      await rpc.start(module, attempt.variant, this.#jobs);
    } catch (error) {
      this.#startFailed(run, attempt, errorMessage(error));

      return;
    }

    if (!run.isStarting(attempt)) {
      return;
    }

    attempt.running();

    try {
      await rpc.run(run.job);
    } catch (error) {
      run.fail(attempt, {
        code: "internal",
        message: `the run could not be sent to the run worker: ${errorMessage(error)}`,
        causes: [],
      });
    }
  }

  #startFailed(run: LaunchedRun, attempt: Attempt, message: string): void {
    if (!run.isStarting(attempt)) {
      return;
    }

    attempt.stop();

    if (attempt.variant === "threaded") {
      this.#threadedFailed = true;
      console.warn(`[TreeTime] the threaded run worker could not start; runs use one thread: ${message}`);
      this.#attempt(run, "single");
    } else {
      run.fail(attempt, { code: "internal", message: `the run worker could not start: ${message}`, causes: [] });
    }
  }
}

export interface RunModules {
  single: () => Promise<WebAssembly.Module>;
  threaded?: (() => Promise<WebAssembly.Module>) | undefined;
}

export interface RunReport {
  event(event: JobEvent): void;
  succeed(outputs: readonly OutputBlob[]): void;
  fail(failure: RunFailure): void;
}

class LaunchedRun {
  readonly job: RunJob;
  readonly #report: RunReport;
  #attempt: Attempt | undefined;
  #ended = false;

  constructor(job: RunJob, report: RunReport) {
    this.job = job;
    this.#report = report;
  }

  begin(variant: ModuleVariant): Attempt {
    this.#attempt = new Attempt(variant);

    return this.#attempt;
  }

  isStarting(attempt: Attempt): boolean {
    return this.#current(attempt) && attempt.state === "starting";
  }

  event(attempt: Attempt, event: JobEvent): void {
    if (this.#current(attempt)) {
      this.#report.event(event);
    }
  }

  output(attempt: Attempt, file: DeliveredFile): void {
    if (this.#current(attempt)) {
      attempt.delivered.push(file);
    }
  }

  succeed(attempt: Attempt, outcome: CommandOutcome): void {
    if (!this.#current(attempt)) {
      return;
    }

    const delivery = deliveredOutputs(outcome.output_files, attempt.delivered);

    if ("problem" in delivery) {
      this.fail(attempt, { code: "internal", message: delivery.problem, causes: [] });
    } else if (this.#end(attempt)) {
      this.#report.succeed(delivery.outputs);
    }
  }

  fail(attempt: Attempt, error: ModuleErrorResponse): void {
    if (this.#end(attempt)) {
      this.#report.fail({ code: error.code, message: error.message, causes: error.causes });
    }
  }

  stop(): void {
    this.#ended = true;
    this.#attempt?.stop();
  }

  #end(attempt: Attempt): boolean {
    if (!this.#current(attempt)) {
      return false;
    }

    this.#ended = true;
    attempt.stop();

    return true;
  }

  #current(attempt: Attempt): boolean {
    return !this.#ended && this.#attempt === attempt;
  }
}

class Attempt {
  readonly variant: ModuleVariant;
  readonly delivered: DeliveredFile[] = [];
  state: "starting" | "running" | "stopped" = "starting";
  #worker: WorkerPort | undefined;
  #rpc: Rpc<RunFunctions, RunPageFunctions> | undefined;
  #timer: ReturnType<typeof setTimeout> | undefined;

  constructor(variant: ModuleVariant) {
    this.variant = variant;
  }

  connect(worker: WorkerPort, rpc: Rpc<RunFunctions, RunPageFunctions>, timer: ReturnType<typeof setTimeout>): void {
    this.#worker = worker;
    this.#rpc = rpc;
    this.#timer = timer;
  }

  running(): void {
    clearTimeout(this.#timer);
    this.state = "running";
  }

  stop(): void {
    if (this.state === "stopped") {
      return;
    }

    this.state = "stopped";
    clearTimeout(this.#timer);
    void Promise.all(this.#rpc?.$rejectPendingCalls() ?? []);
    this.#rpc?.$close();
    this.#worker?.terminate();
  }
}

function stoppedRunFailure(message: string): ModuleErrorResponse {
  const bytes = FAILED_ALLOCATION.exec(message)?.groups?.["bytes"];

  if (bytes === undefined) {
    return { code: "internal", message: `the run stopped: ${message}`, causes: [] };
  }

  return {
    code: "execution",
    message: `TreeTime ran out of browser memory while allocating ${formatBytes(Number(bytes))}. The TreeTime CLI has no browser memory limit.`,
    causes: message.split("\n"),
  };
}
