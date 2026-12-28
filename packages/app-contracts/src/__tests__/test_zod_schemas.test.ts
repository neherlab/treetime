import { z } from "zod";

import catalogJson from "../../setting-catalog.json";
import {
  zAncestralConfig,
  zCheckConfigResponse,
  zClockConfig,
  zCoalescentPrior,
  zCommandResults,
  zErrorResponse,
  zJobEvent,
  zLogEvent,
  zLogLevel,
  zOptimizeConfig,
  zPruneConfig,
  zRunRequest,
  zSettingCatalog,
  zSettingDifference,
  zTimetreeConfig,
  zVersionInfo,
} from "../generated/zod.gen";

interface SchemaCase {
  name: string;
  schema: { safeParse(value: unknown): { success: boolean } };
}

const CONFIG_CASES: SchemaCase[] = [
  { name: "TimetreeConfig", schema: zTimetreeConfig },
  { name: "OptimizeConfig", schema: zOptimizeConfig },
  { name: "PruneConfig", schema: zPruneConfig },
  { name: "AncestralConfig", schema: zAncestralConfig },
  { name: "ClockConfig", schema: zClockConfig },
];

describe("zod_schemas command configs", () => {
  test.each(CONFIG_CASES)("$name accepts an empty object because every setting has a default", ({ schema }) => {
    expect(schema.safeParse({}).success).toBe(true);
  });

  test.each(CONFIG_CASES)("$name accepts the input and output settings", ({ schema }) => {
    expect(schema.safeParse({ tree: "t.nwk", output_all: "out", output_selection: ["nwk"] }).success).toBe(true);
  });

  test.each(CONFIG_CASES)("$name rejects an output selection outside its enum", ({ schema }) => {
    expect(schema.safeParse({ output_selection: ["NotAnOutput"] }).success).toBe(false);
  });

  test("timetree config leaves an unset setting out because the defaults come from the setting catalog", () => {
    expect(zTimetreeConfig.parse({})).toStrictEqual({});
  });

  test("timetree config rejects null for a setting that can be unset", () => {
    expect(zTimetreeConfig.safeParse({ clock_rate: null }).success).toBe(false);
  });

  test("timetree config accepts nested settings", () => {
    expect(zTimetreeConfig.safeParse({ tree: "t.nwk", relax: [1, 0.5], max_iter: 4, seed: 7 }).success).toBe(true);
  });

  test.each([
    { name: "TimetreeConfig", parse: (value: unknown) => zTimetreeConfig.parse(value).seed },
    { name: "AncestralConfig", parse: (value: unknown) => zAncestralConfig.parse(value).seed },
  ])("$name parses the 64-bit seed as a number that JSON can send", ({ parse }) => {
    const seed = parse({ seed: 42 });
    expect(JSON.stringify({ seed })).toBe('{"seed":42}');
  });

  test("timetree config rejects a seed beyond the largest exact JSON integer", () => {
    expect(zTimetreeConfig.safeParse({ seed: Number.MAX_SAFE_INTEGER + 2 }).success).toBe(false);
  });

  test("timetree config rejects a negative seed", () => {
    expect(zTimetreeConfig.safeParse({ seed: -1 }).success).toBe(false);
  });

  test.each([
    { coalescent: 0.01, accepted: true },
    { coalescent: "0.01", accepted: true },
    { coalescent: "10y", accepted: true },
    { coalescent: ".5w", accepted: true },
    { coalescent: "skyline", accepted: true },
    { coalescent: 0, accepted: false },
    { coalescent: "0", accepted: false },
    { coalescent: "0y", accepted: false },
    { coalescent: "0.0e5d", accepted: false },
  ])("timetree config accepts the coalescent prior $coalescent: $accepted", ({ coalescent, accepted }) => {
    expect(zTimetreeConfig.safeParse({ coalescent }).success).toBe(accepted);
  });

  test("clock config rejects an unknown reroot method", () => {
    expect(zClockConfig.safeParse({ reroot: "newton" }).success).toBe(false);
  });

  test("ancestral config rejects a wrong type", () => {
    expect(zAncestralConfig.safeParse({ tree: "t.nwk", dense: "yes" }).success).toBe(false);
  });

  test("ancestral config rejects an unknown method", () => {
    expect(zAncestralConfig.safeParse({ method_anc: "bogus" }).success).toBe(false);
  });

  test("optimize config rejects a negative iteration count", () => {
    expect(zOptimizeConfig.safeParse({ max_iter: -3 }).success).toBe(false);
  });

  test("prune config rejects a non-numeric branch length threshold", () => {
    expect(zPruneConfig.safeParse({ collapse_short: "short" }).success).toBe(false);
  });
});

describe("zod_schemas tagged unions", () => {
  test.each([
    { name: "CheckConfigResponse", schema: zCheckConfigResponse, tag: "status" },
    { name: "CoalescentPrior", schema: zCoalescentPrior, tag: "kind" },
    { name: "CommandResults", schema: zCommandResults, tag: "command" },
    { name: "JobEvent", schema: zJobEvent, tag: "type" },
    { name: "SettingDifference", schema: zSettingDifference, tag: "kind" },
  ])("$name is a discriminated union on `$tag`", ({ schema, tag }) => {
    expect(schema).toBeInstanceOf(z.ZodDiscriminatedUnion);
    expect(schema.def.discriminator).toBe(tag);
  });

  test("an unknown tag is reported at the tag with the known values", () => {
    expect(zJobEvent.safeParse({ type: "done", data: {} }).error?.issues).toMatchObject([
      { code: "invalid_union", path: ["type"], options: ["progress", "log", "iteration", "warning"] },
    ]);
  });

  test("a job event is checked against the variant its type names", () => {
    expect(zJobEvent.safeParse({ type: "warning", data: { level: "info", message: "x" } }).success).toBe(false);
    expect(zJobEvent.safeParse({ type: "log", data: { level: "info", message: "x" } }).success).toBe(true);
  });

  test("an iteration event reads non-finite values", () => {
    const event = {
      type: "iteration",
      data: {
        iteration: 2,
        n_diff: 0,
        n_resolved: 0,
        max_time_change: 0.1,
        rms_time_change: 0.01,
        n_date_presence_changes: 0,
        log_lh_time: -12.5,
        log_lh_coal: "inf",
        clock_rate: 0.001,
        r_squared: 0.8,
      },
    };

    expect(zJobEvent.parse(event)).toStrictEqual(event);
  });

  test("a variant needs the fields of its tag", () => {
    expect(zCoalescentPrior.safeParse({ kind: "fixed" }).success).toBe(false);
    expect(zCoalescentPrior.safeParse({ kind: "fixed", tc: "0.01", unit: "substitutions-per-site" }).success).toBe(
      true,
    );
  });

  test("an unknown field in a closed request object is rejected", () => {
    expect(zRunRequest.safeParse({ command: "clock", config: {}, jobs: 1 }).success).toBe(true);
    expect(zRunRequest.safeParse({ command: "clock", config: {}, jobs: 1, extra: 1 }).error?.issues).toMatchObject([
      { code: "unrecognized_keys", keys: ["extra"] },
    ]);
  });

  test("a run needs at least one thread", () => {
    expect(zRunRequest.safeParse({ command: "clock", config: {}, jobs: 0 }).success).toBe(false);
  });
});

describe("zod_schemas error and enum shapes", () => {
  test("error response accepts a well-formed error", () => {
    expect(zErrorResponse.safeParse({ code: "invalid-input", message: "bad input", causes: [] }).success).toBe(true);
  });

  test("error response rejects a missing message", () => {
    expect(zErrorResponse.safeParse({ code: "invalid-input", causes: [] }).success).toBe(false);
  });

  test("error response rejects a code the back end does not send", () => {
    expect(zErrorResponse.safeParse({ code: "E_BAD", message: "bad input", causes: [] }).success).toBe(false);
  });

  test.each(["trace", "debug", "info", "warn", "error"])("zLogLevel accepts %s, the spelling Rust sends", (level) => {
    expect(zLogLevel.safeParse(level).success).toBe(true);
  });

  test("log level rejects an unknown level", () => {
    expect(zLogLevel.safeParse("fatal").success).toBe(false);
  });

  test("log event rejects an out-of-alphabet level", () => {
    expect(zLogEvent.safeParse({ level: "verbose", message: "x" }).success).toBe(false);
  });

  test("version info rejects a non-string version", () => {
    expect(zVersionInfo.safeParse({ version: 1 }).success).toBe(false);
  });
});

describe("zod_schemas setting catalog", () => {
  test("the generated setting catalog matches its schema", () => {
    expect(zSettingCatalog.safeParse(catalogJson).error).toBeUndefined();
  });
});
