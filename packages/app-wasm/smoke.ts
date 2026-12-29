import assert from "node:assert/strict";
import { existsSync, readFileSync } from "node:fs";
import { join, resolve } from "node:path";
import { parseArgs } from "node:util";

import {
  type CheckConfigResponse,
  type CommandOutcome,
  type FinishedRun,
  type InputFacts,
  type JobEvent,
  type WebCommand,
  zCheckConfigResponse,
  zCladeInRuns,
  zCommandOutcome,
  zErrorResponse,
  zInputFacts,
  zJobEvent,
  zRunComparison,
  zRunView,
  zTreeBuildMethod,
  zVersionInfo,
} from "@neherlab/app-contracts";
import * as z from "zod";

import type { MainModule } from "./pkg/app_wasm.js";

const PACKAGE = resolve("packages/app-wasm/pkg");

const DATASET = resolve("data/flu/h3n2/20");

const RUN_FOLDER = "/run";

const INPUT_FOLDER = `${RUN_FOLDER}/inputs`;

const OUTPUT_FOLDER = "/outputs";

const DUPLICATE_METADATA = "metadata-with-duplicate.tsv";

const CONTRACT_TREE_BUILDERS = zTreeBuildMethod.options.map((option) => option.value);

const NATIVE_TREE_BUILDERS = CONTRACT_TREE_BUILDERS.filter((method) => method.startsWith("native-"));

const HAS_PROJECT_ARCHIVES = existsSync("/.cargo/wasm-mt-env.toml");

const KEEP_ALIVE_INTERVAL_MS = 1000;

const nodeDataSchema = z.object({ tree_build: z.object({ threads: z.number() }) });

const moduleSchema = z.object({
  // oxlint-disable-next-line unicorn/no-instanceof-builtins -- the imported module belongs to this realm, so instanceof Function is reliable
  default: z.custom<ModuleFactory>((value) => value instanceof Function),
});

const { jobs } = parseArgs({ options: { jobs: { type: "string" } } }).values;

const threads = jobs === undefined ? undefined : Number(jobs);

assert.ok(threads === undefined || (Number.isSafeInteger(threads) && threads > 0), `--jobs ${String(jobs)}`);

const createSingleModule = await moduleFactory("st");

const query = await createSingleModule();

const metadata = readFileSync(join(DATASET, "metadata.tsv"), "utf8");

const dataset = new Map<string, Uint8Array | string>([
  ["tree.nwk", readFileSync(join(DATASET, "tree.nwk"))],
  ["aln.fasta.xz", readFileSync(join(DATASET, "aln.fasta.xz"))],
  ["metadata.tsv", metadata],
  [DUPLICATE_METADATA, withDuplicateRow(metadata)],
]);

writeInputs(query, dataset);

parsed(zVersionInfo, query.versionInfo());

// oxlint-disable-next-line anti-slop/no-runtime-typeof -- the check is that the glue exports the file system functions that the workers call
assert.deepEqual([typeof query.FS.mount, typeof query.WORKERFS.mount], ["function", "function"]);

await checkTimetreeRun();

await checkClockRunWarning();

await checkFailedRun();

await checkTreeBuilds();

async function checkTimetreeRun(): Promise<void> {
  const facts = parsed(
    zInputFacts,
    query.checkInputs({
      command: "timetree",
      config: { tree: "tree.nwk", metadata: "metadata.tsv", alignment: ["aln.fasta.xz"] },
    }),
  );

  const checked = checkConfig(
    "timetree",
    "tree: tree.nwk\nmetadata: metadata.tsv\nalignment: [aln.fasta.xz]\nmax_iter: 2\nseed: 1\n",
    facts,
  );

  const result = await run("timetree", checked);
  const finished = copyOutputs("timetree", result);
  const view = parsed(zRunView, query.runResults(finished));

  const compared = {
    command: finished.command,
    config: finished.config,
    inputs: { "tree.nwk": "tree" },
    duplicate_key: "timetree",
  };

  const comparison = parsed(
    zRunComparison,
    query.compareRuns({
      first: { ...compared, folder: finished.folder },
      second: { ...compared, folder: finished.folder },
    }),
  );

  const root = view.results.tree?.nodes[0]?.name;

  assert.ok(root !== undefined, "the time tree run wrote an Auspice tree");

  const clade = parsed(
    zCladeInRuns,
    query.cladeInRuns({ run: finished, node: root, others: [{ id: "same", title: "same", run: finished }] }),
  );

  assert.deepEqual(
    [
      facts.alignments.length,
      eventTypes(result.events),
      result.outcome.output_files.some((file) => file.kind === "auspice"),
      view.auspice !== undefined,
      comparison.settings?.same_settings_and_inputs,
      comparison.first !== undefined && comparison.second !== undefined,
      clade.matches.map((match) => match.node),
    ],
    [1, ["iteration", "log", "progress"], true, true, true, true, [root]],
  );
}

async function checkClockRunWarning(): Promise<void> {
  const checked = checkConfig("clock", `tree: tree.nwk\nmetadata: ${DUPLICATE_METADATA}\n`);

  const { events } = await run("clock", checked);

  assert.deepEqual(
    events.flatMap((event) => (event.type === "warning" ? [event.data.kind] : [])),
    ["duplicate-metadata-names"],
  );
}

async function checkFailedRun(): Promise<void> {
  const checked = checkConfig("clock", "tree: missing.nwk\nmetadata: metadata.tsv\n");

  const failure = await run("clock", checked).then(
    () => undefined,
    // oxlint-disable-next-line anti-slop/no-unknown-parameters -- a rejected run carries any value; the test parses it with the error schema
    (error: unknown) => zErrorResponse.parse(error),
  );

  assert.equal(failure?.code, "invalid-input", JSON.stringify(failure));
}

async function checkTreeBuilds(): Promise<void> {
  const methods = parsed(zVersionInfo, query.versionInfo()).tree_builders;

  if (HAS_PROJECT_ARCHIVES) {
    assert.deepEqual(
      methods.toSorted(),
      CONTRACT_TREE_BUILDERS.toSorted(),
      "archive-equipped container builds must provide every tree-building method of the contract",
    );
  } else {
    assert.deepEqual(
      [
        methods.map((method) => zTreeBuildMethod.parse(method)).length,
        new Set(methods).size,
        NATIVE_TREE_BUILDERS.filter((method) => !methods.includes(method)),
      ],
      [methods.length, methods.length, []],
      "every reported tree-building method must belong to the contract and include the native methods",
    );
  }

  const samples = metadata
    .trim()
    .split("\n")
    .slice(1)
    .flatMap((line) => line.split("\t").slice(0, 1));

  const results = [];

  for (const method of methods) {
    results.push(await treeBuild("build", method, samples), await treeBuild("timetree", method, samples));
  }

  assert.deepEqual(
    results,
    methods.flatMap((method) => [
      { method, command: "build", missing: [], threads: undefined },
      { method, command: "timetree", missing: [], threads: threads ?? 1 },
    ]),
  );
}

async function treeBuild(command: "build" | "timetree", method: string, samples: string[]): Promise<TreeBuildResult> {
  const text =
    command === "build"
      ? `alignment: [aln.fasta.xz]\ntree_builder: ${method}\nseed: 1\n`
      : `alignment: [aln.fasta.xz]\nmetadata: metadata.tsv\nbuild_tree: true\ntree_builder: ${method}\nseed: 1\noutput_selection: [all]\n`;

  const checked = checkConfig(command, text);
  const { module, outcome } = await run(command, checked);
  const read = (path: string) => new TextDecoder().decode(module.FS.readFile(`${RUN_FOLDER}/${path}`));
  const newick = outcome.output_files.find((file) => file.path.endsWith(".nwk"));
  const nodeData = outcome.output_files.find((file) => file.path.endsWith(".node-data.json"));
  const newickText = command === "build" && newick !== undefined ? read(newick.path) : undefined;

  return {
    method,
    command,
    missing: newickText === undefined ? [] : samples.filter((sample) => !newickText.includes(sample)),
    threads:
      nodeData === undefined ? undefined : nodeDataSchema.parse(JSON.parse(read(nodeData.path))).tree_build.threads,
  };
}

async function run(command: WebCommand, checked: CheckConfigResponse): Promise<RunResult> {
  assert.ok(checked.status === "valid", JSON.stringify(checked));

  const module = await runModule();
  const received: JobEvent[] = [];

  writeInputs(module, dataset);

  const outcome = parsed(
    zCommandOutcome,
    await keepingNodeAlive(
      module.runCommand({ command, config: checked.config, jobs: threads ?? 1 }, (event) => {
        received.push(event);
      }),
    ),
  );

  const events = received.map((event) => parsed(zJobEvent, event));

  const naming = outcome.output_files.filter((file) =>
    new TextDecoder().decode(module.FS.readFile(`${RUN_FOLDER}/${file.path}`)).includes(`${RUN_FOLDER}/`),
  );

  assert.deepEqual(
    naming.map((file) => file.path),
    [],
    `the output files of the ${command} run name the worker folder`,
  );

  return { module, outcome, events, run: { command, config: checked.config, folder: RUN_FOLDER } };
}

function checkConfig(command: WebCommand, text: string, facts?: InputFacts): CheckConfigResponse {
  return parsed(
    zCheckConfigResponse,
    query.checkConfig(facts === undefined ? { command, text } : { command, text, input_facts: facts }),
  );
}

function parsed<T>(schema: z.ZodType, value: T): T {
  schema.parse(value);

  return value;
}

function copyOutputs(name: string, { module, outcome, run: finished }: RunResult): FinishedRun {
  const folder = `${OUTPUT_FOLDER}/${name}`;

  for (const file of outcome.output_files) {
    const path = `${folder}/${file.path}`;

    query.FS.mkdirTree(path.slice(0, path.lastIndexOf("/")));
    query.FS.writeFile(path, module.FS.readFile(`${RUN_FOLDER}/${file.path}`));
  }

  return { ...finished, folder };
}

function writeInputs(module: WasmModule, files: Map<string, Uint8Array | string>): void {
  module.FS.mkdirTree(INPUT_FOLDER);

  for (const [name, content] of files) {
    module.FS.writeFile(`${INPUT_FOLDER}/${name}`, content);
  }
}

function eventTypes(events: JobEvent[]): string[] {
  return [...new Set(events.map((event) => event.type))].toSorted();
}

function withDuplicateRow(text: string): string {
  const [header = "", first = "", ...rows] = text.trimEnd().split("\n");

  return [header, first, first, ...rows].join("\n");
}

async function runModule(): Promise<WasmModule> {
  if (threads === undefined) {
    return createSingleModule();
  }

  const createThreadedModule = await moduleFactory("mt");

  Object.assign(globalThis, { treetimeJobs: threads });

  return createThreadedModule();
}

async function keepingNodeAlive<T>(pending: Promise<T>): Promise<T> {
  const timer = setInterval(() => undefined, KEEP_ALIVE_INTERVAL_MS);

  try {
    return await pending;
  } finally {
    clearInterval(timer);
  }
}

async function moduleFactory(build: "st" | "mt"): Promise<ModuleFactory> {
  return moduleSchema.parse(await import(join(PACKAGE, build, "app_wasm.js"))).default;
}

// oxlint-disable-next-line anti-slop/no-unknown-parameters -- the Emscripten factory takes options of any shape
type ModuleFactory = (options?: unknown) => Promise<MainModule>;

type WasmModule = MainModule;

interface RunResult {
  module: WasmModule;
  outcome: CommandOutcome;
  events: JobEvent[];
  run: FinishedRun;
}

interface TreeBuildResult {
  method: string;
  command: string;
  missing: string[];
  threads: number | undefined;
}
