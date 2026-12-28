import { DateTime } from "luxon";

import type { RunEvent } from "../../store/runs";
import { EMPTY_PROGRESS, countWarnings, filterLog, foldRunEvents, runProgress } from "../progress";

const START = "2026-09-25T10:00:00.000Z";

const STARTED = { ...EMPTY_PROGRESS, startedAt: DateTime.fromISO(START) };

const EVENTS: RunEvent[] = [
  {
    seq: 1,
    time: "2026-09-25T10:00:01.000Z",
    type: "progress",
    data: { stage: "Reading input", fraction: 0.1, message: "" },
  },
  { seq: 2, time: "2026-09-25T10:00:01.500Z", type: "log", data: { level: "info", message: "Read 86 sequences" } },
  {
    seq: 3,
    time: "2026-09-25T10:00:02.000Z",
    type: "progress",
    data: { stage: "Reading input", fraction: 0.2, message: "tree" },
  },
  {
    seq: 4,
    time: "2026-09-25T10:00:04.000Z",
    type: "progress",
    data: { stage: "Time tree", fraction: 0.5, message: "" },
  },
  {
    seq: 5,
    time: "2026-09-25T10:00:05.000Z",
    type: "log",
    data: { level: "warn", message: "Coalescent likelihood is not finite" },
  },
  {
    seq: 6,
    time: "2026-09-25T10:00:06.000Z",
    type: "iteration",
    data: {
      iteration: 0,
      n_diff: 1,
      n_resolved: 0,
      max_time_change: 0.5,
      rms_time_change: 0.1,
      n_date_presence_changes: 0,
      log_lh_seq: -100,
      log_lh_time: "inf",
      log_lh_coal: "nan",
      clock_rate: 0.001,
    },
  },
];

describe("run event folding", () => {
  test("stages keep the time they started and ended", () => {
    const progress = runProgress({
      events: EVENTS,
      status: "cancelled",
      createdAt: START,
      finishedAt: "2026-09-25T10:00:07.000Z",
    });

    expect(progress.stages).toStrictEqual([
      { seq: 1, name: "Reading input", startSeconds: 1, endSeconds: 4 },
      { seq: 4, name: "Time tree", startSeconds: 4, endSeconds: 7 },
    ]);
  });

  test("non-finite iteration values become infinities and NaN, missing values stay absent", () => {
    const [point] = foldRunEvents(STARTED, EVENTS).iterations;

    expect(point).toStrictEqual({
      iteration: 0,
      clockRate: 0.001,
      rSquared: undefined,
      maxTimeChange: 0.5,
      rmsTimeChange: 0.1,
      logLhTime: Number.POSITIVE_INFINITY,
    });
  });

  test("replaying events from an earlier offset does not duplicate them", () => {
    const once = foldRunEvents(STARTED, EVENTS);
    const twice = foldRunEvents(once, EVENTS);

    expect(twice).toStrictEqual(once);
  });
});

describe("log filters", () => {
  const entries = foldRunEvents(STARTED, EVENTS).entries;

  test("the log holds stage changes and log lines in event order", () => {
    expect(entries.map((entry) => [entry.kind, entry.message])).toStrictEqual([
      ["stage", "Reading input"],
      ["log", "Read 86 sequences"],
      ["stage", "Time tree"],
      ["log", "Coalescent likelihood is not finite"],
    ]);
  });

  test("warnings and search select their lines", () => {
    expect({
      warnings: filterLog(entries, "warnings", "").map((entry) => entry.seq),
      search: filterLog(entries, "all", "  SEQUENCES ").map((entry) => entry.seq),
      count: countWarnings(entries),
    }).toStrictEqual({ warnings: [5], search: [2], count: 1 });
  });
});
