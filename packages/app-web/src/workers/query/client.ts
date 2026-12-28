import { errorMessage } from "@neherlab/app-contracts";

import { connectRpc, type Rpc, type RpcPort, workerError } from "../rpc";
import { QUERY_PAGE_ARGUMENTS, type QueryFunctions, type QueryPageFunctions } from "./protocol";

export class QueryWorker {
  readonly #startWorker: () => QueryWorkerPort;
  readonly #module: () => Promise<WebAssembly.Module>;
  #link: QueryLink | undefined;

  constructor(options: { startWorker: () => QueryWorkerPort; module: () => Promise<WebAssembly.Module> }) {
    this.#startWorker = options.startWorker;
    this.#module = options.module;
  }

  async call<Name extends Exclude<keyof QueryFunctions, "start">>(
    name: Name,
    ...args: Parameters<QueryFunctions[Name]>
  ): Promise<Awaited<ReturnType<QueryFunctions[Name]>>> {
    const link = this.#current();

    try {
      await link.started;

      return await link.rpc.$call(name, ...args);
    } catch (error) {
      throw workerError(error);
    }
  }

  dispose(): void {
    if (this.#link !== undefined) {
      this.#lose(this.#link, "the page closed the query worker");
    }
  }

  #current(): QueryLink {
    this.#link ??= this.#open();

    return this.#link;
  }

  #open(): QueryLink {
    const worker = this.#startWorker();
    const lost = (message: string): void => {
      this.#lose(link, message);
    };

    const rpc = connectRpc<QueryFunctions, QueryPageFunctions>(
      worker,
      { crashed: lost },
      { arguments: QUERY_PAGE_ARGUMENTS, onProtocolError: lost },
    );

    worker.addEventListener("error", (event) => {
      event.preventDefault();
      lost(event.message === "" ? "the query worker stopped with an error" : event.message);
    });
    worker.addEventListener("messageerror", () => {
      lost("the query worker sent a message that the page cannot read");
    });

    const started = this.#module().then(async (module) => rpc.start(module));
    const link: QueryLink = { worker, rpc, started };

    started.catch((error: unknown) => {
      lost(errorMessage(error));
    });

    return link;
  }

  #lose(link: QueryLink, message: string): void {
    if (this.#link !== link) {
      return;
    }

    this.#link = undefined;
    link.rpc.$close(new QueryWorkerLost(message));
    link.worker.terminate();
  }
}

export class QueryWorkerLost extends Error {
  constructor(message: string) {
    super(`the query worker stopped: ${message}`);
    this.name = "QueryWorkerLost";
  }
}

export interface QueryWorkerPort extends RpcPort {
  addEventListener(type: "message", listener: (event: MessageEvent) => void): void;
  addEventListener(type: "error", listener: (event: ErrorEvent) => void): void;
  addEventListener(type: "messageerror", listener: (event: MessageEvent) => void): void;
  terminate(): void;
}

interface QueryLink {
  worker: QueryWorkerPort;
  rpc: Rpc<QueryFunctions, QueryPageFunctions>;
  started: Promise<void>;
}
