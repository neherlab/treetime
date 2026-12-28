import { errorMessage, zErrorResponse } from "@neherlab/app-contracts";
import { type BirpcReturn, createBirpc } from "birpc";
import * as z from "zod";

const NO_TIMEOUT = -1;

const requestFrameSchema = z.strictObject({
  t: z.literal("q"),
  i: z.string().optional(),
  m: z.string(),
  a: z.array(z.unknown()),
  o: z.boolean().optional(),
});

const responseFrameSchema = z.strictObject({
  t: z.literal("s"),
  i: z.string(),
  r: z.unknown().optional(),
  e: z.unknown().optional(),
});

const frameSchema = z.discriminatedUnion("t", [requestFrameSchema, responseFrameSchema]);

const IGNORED_FRAME: Frame = { t: "s", i: "" };

export function connectRpc<Remote extends object, Local extends object>(
  port: RpcPort,
  local: Local,
  options: RpcOptions<Remote, Local>,
): Rpc<Remote, Local> {
  const methods: ReadonlyMap<string, z.ZodType> = new Map(Object.entries(options.arguments));
  const listeners = new Map<RpcListener, (event: MessageEvent) => void>();

  port.addEventListener("messageerror", () => {
    options.onProtocolError("the worker link received a message that it cannot read");
  });

  return createBirpc<Remote, Local>(local, {
    post: (frame) => {
      port.postMessage(frame);
    },
    on: (listener) => {
      const wrapped = (event: MessageEvent): void => {
        listener(event.data);
      };

      listeners.set(listener, wrapped);
      port.addEventListener("message", wrapped);
    },
    off: (listener) => {
      const wrapped = listeners.get(listener);

      if (wrapped !== undefined) {
        port.removeEventListener("message", wrapped);
        listeners.delete(listener);
      }
    },
    deserialize: (data) => checkedFrame(data, methods, options.onProtocolError),
    eventNames: options.eventNames ?? [],
    timeout: NO_TIMEOUT,
  });
}

// oxlint-disable-next-line anti-slop/no-unknown-parameters -- the reason of a rejected worker call can be any value; this reads the error of the module from it
export function workerError(reason: unknown): Error {
  const response = zErrorResponse.safeParse(reason);

  if (response.success) {
    return new ModuleError(response.data);
  }

  return reason instanceof Error ? reason : new Error(errorMessage(reason));
}

export class ModuleError extends Error {
  readonly response: ModuleErrorResponse;

  constructor(response: ModuleErrorResponse) {
    super(response.message);
    this.name = "ModuleError";
    this.response = response;
  }
}

export type ModuleErrorResponse = z.infer<typeof zErrorResponse>;

export type Rpc<Remote extends object, Local extends object> = BirpcReturn<Remote, Local>;

export interface RpcPort {
  // oxlint-disable-next-line anti-slop/no-unknown-parameters -- a port posts any structured-clone value; the receiving side parses each frame
  postMessage(message: unknown): void;
  addEventListener(type: "message" | "messageerror", listener: (event: MessageEvent) => void): void;
  removeEventListener(type: "message", listener: (event: MessageEvent) => void): void;
}

export interface WorkerPort extends RpcPort {
  addEventListener(type: "message" | "messageerror", listener: (event: MessageEvent) => void): void;
  addEventListener(type: "error", listener: (event: ErrorEvent) => void): void;
  terminate(): void;
}

export interface RpcOptions<Remote extends object, Local extends object> {
  arguments: ArgumentSchemas<Local>;
  eventNames?: Array<keyof Remote>;
  onProtocolError: (message: string) => void;
}

export type ArgumentSchemas<Local extends object> = { readonly [Name in keyof Local]: z.ZodType };

// oxlint-disable-next-line anti-slop/no-unknown-parameters -- birpc hands each frame to its listener untyped
type RpcListener = (data: unknown) => void;

function checkedFrame(
  // oxlint-disable-next-line anti-slop/no-unknown-parameters -- a frame of the other side arrives untyped; it is parsed with the frame schema
  data: unknown,
  methods: ReadonlyMap<string, z.ZodType>,
  onProtocolError: (message: string) => void,
): Frame {
  const frame = frameSchema.safeParse(data);

  if (!frame.success) {
    onProtocolError(`the worker link received a malformed message: ${z.prettifyError(frame.error)}`);

    return IGNORED_FRAME;
  }

  if (frame.data.t === "s") {
    return frame.data;
  }

  const { m: method, a: args } = frame.data;
  const schema = methods.get(method);

  if (schema === undefined) {
    onProtocolError(`the worker link received a call of the unknown function \`${method}\``);

    return IGNORED_FRAME;
  }

  const checked = schema.safeParse(args);

  if (!checked.success) {
    onProtocolError(`the worker link received a malformed call of \`${method}\`: ${z.prettifyError(checked.error)}`);

    return IGNORED_FRAME;
  }

  return frame.data;
}

type Frame = z.infer<typeof frameSchema>;
