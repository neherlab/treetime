import { errorMessage, type JobEvent } from "@neherlab/app-contracts";

import type { OutputBlob, RunFailure, RunHandle } from "../../store/runs";
import { connectRpc, type ModuleErrorResponse, type Rpc, type RpcPort } from "../rpc";
import {
  type ModuleVariant,
  type OutputMessage,
  RUN_PAGE_ARGUMENTS,
  type RunFunctions,
  type RunJob,
  type RunPageFunctions,
} from "./protocol";

export const RUN_START_TIMEOUT_MS = 60_000;

export class RunHost {
  readonly #startWorker: () => RunWorkerPort;
  readonly #modules: RunModules;
  readonly #jobs: number;
  readonly #startTimeoutMs: number;
  #threadedFailed = false;

  constructor(options: {
    startWorker: () => RunWorkerPort;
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

    this.#attempt(run);

    return { stop: () => run.stop() };
  }

  #attempt(run: LaunchedRun): void {
    const variant: ModuleVariant = this.#modules.threaded === undefined || this.#threadedFailed ? "single" : "threaded";
    const attempt = run.begin(variant);

    let worker: RunWorkerPort;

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
        run.fail(attempt, { code: "internal", message: `the run stopped: ${message}`, causes: [] });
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
        done: () => {
          run.succeed(attempt);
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
    worker.addEventListener("messageerror", () => {
      lost("the run worker sent a message that the page cannot read");
    });

    const timer = setTimeout(() => {
      this.#startFailed(run, attempt, `the run worker did not start within ${String(this.#startTimeoutMs / 1000)} s`);
    }, this.#startTimeoutMs);

    attempt.connect(worker, rpc, timer);
    void this.#start(run, attempt, rpc, variant);
  }

  async #start(
    run: LaunchedRun,
    attempt: Attempt,
    rpc: Rpc<RunFunctions, RunPageFunctions>,
    variant: ModuleVariant,
  ): Promise<void> {
    try {
      const load = variant === "threaded" ? this.#modules.threaded : this.#modules.single;
      const module = await (load ?? this.#modules.single)();

      await rpc.start(module, variant, this.#jobs);
    } catch (error) {
      this.#startFailed(run, attempt, errorMessage(error));

      return;
    }

    if (run.isStarting(attempt)) {
      attempt.running();
      void rpc.run(run.job);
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
      this.#attempt(run);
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

export interface RunWorkerPort extends RpcPort {
  addEventListener(type: "message", listener: (event: MessageEvent) => void): void;
  addEventListener(type: "error", listener: (event: ErrorEvent) => void): void;
  addEventListener(type: "messageerror", listener: (event: MessageEvent) => void): void;
  terminate(): void;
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

  output(attempt: Attempt, { blob, ...file }: OutputMessage): void {
    if (this.#current(attempt)) {
      attempt.outputs.push({ ...file, blob });
    }
  }

  succeed(attempt: Attempt): void {
    if (this.#end(attempt)) {
      this.#report.succeed(attempt.outputs);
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
  readonly outputs: OutputBlob[] = [];
  state: "starting" | "running" | "stopped" = "starting";
  #worker: RunWorkerPort | undefined;
  #rpc: Rpc<RunFunctions, RunPageFunctions> | undefined;
  #timer: ReturnType<typeof setTimeout> | undefined;

  constructor(variant: ModuleVariant) {
    this.variant = variant;
  }

  connect(worker: RunWorkerPort, rpc: Rpc<RunFunctions, RunPageFunctions>, timer: ReturnType<typeof setTimeout>): void {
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
    this.#rpc?.$rejectPendingCalls();
    this.#rpc?.$close();
    this.#worker?.terminate();
  }
}
