import { DateTime } from "luxon";

import { newRun, type Run, settled } from "../runs";

describe("run end", () => {
  test("a Stop during output writing ends the run cancelled without outputs", () => {
    const stopped = settled(started(), { status: "cancelled" }, AT);
    const late = settled(stopped, { status: "succeeded", outputs: [OUTPUT] }, AT);

    expect([late.status, late.outputs]).toStrictEqual(["cancelled", []]);
  });

  test("a Stop after a committed success changes nothing", () => {
    const succeeded = settled(started(), { status: "succeeded", outputs: [OUTPUT] }, AT);

    expect(settled(succeeded, { status: "cancelled" }, AT)).toBe(succeeded);
  });

  test("a running run that succeeds publishes its outputs", () => {
    const succeeded = settled(started(), { status: "succeeded", outputs: [OUTPUT] }, AT);

    expect([succeeded.status, succeeded.outputs]).toStrictEqual(["succeeded", [OUTPUT]]);
  });
});

const AT = DateTime.fromISO("2026-12-28T10:00:00Z");

const OUTPUT = { path: "auspice.json", kind: "auspice", description: "Auspice", blob: new Blob(["{}"]) } as const;

function started(): Run {
  return newRun(
    {
      command: "prune",
      config: {},
      code: { command_line: [], command_line_text: "", yaml: [], yaml_text: "", config_file: "", config_command: "" },
      changedSettings: [],
      inputs: [],
      sources: {},
      parked: {},
    },
    "run",
    AT,
  );
}
