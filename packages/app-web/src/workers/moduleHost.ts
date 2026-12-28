import { type EmscriptenOptions, ErrorLines, instantiateModule } from "./instantiate";

export const NO_ERROR_LINES_MESSAGE = "the WebAssembly module stopped without an error message";

export class ModuleHost<Module> {
  readonly #onCrash: (message: string) => void;
  readonly #errors: ErrorLines;
  #module: Promise<Module> | undefined;
  #crashed = false;

  constructor(onCrash: (message: string) => void) {
    this.#onCrash = onCrash;
    this.#errors = new ErrorLines(() => {
      this.#crash();
    });
  }

  start(module: WebAssembly.Module, create: (options: EmscriptenOptions) => Promise<Module>): Promise<void> {
    if (this.#module !== undefined) {
      throw new Error("the worker received a second start call");
    }

    this.#module = instantiateModule(module, create, this.#errors);

    return this.#module.then(() => undefined);
  }

  async ready(): Promise<Module> {
    if (this.#module === undefined) {
      throw new Error("the worker received a call before its start call");
    }

    return this.#module;
  }

  async guard<T>(call: (module: Module) => T | Promise<T>): Promise<T> {
    const module = await this.ready();

    try {
      return await call(module);
    } catch (error) {
      if (error instanceof WebAssembly.RuntimeError) {
        this.#errors.error(error.message);
        this.#crash();
      }

      throw error;
    }
  }

  fail(message: string): void {
    this.#errors.error(message);
    this.#crash();
  }

  #crash(): void {
    if (this.#crashed) {
      return;
    }

    this.#crashed = true;

    const lines = this.#errors.lines();

    this.#onCrash(lines.length === 0 ? NO_ERROR_LINES_MESSAGE : lines.join("\n"));
  }
}
