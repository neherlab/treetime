import type { WebCommand } from "@neherlab/app-contracts";
import { fuzzyFilter } from "@neherlab/app-ui/fuzzy";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import type { DateTime } from "luxon";

import { dayLabel } from "../format";
import type { Run } from "../store/runs";

interface RunGroup {
  label: string;
  runs: Run[];
}

export function listedRuns(runs: readonly Run[], filter: string, command: WebCommand | null): Run[] {
  const candidates = runs.filter((run) => command === null || run.command === command);

  return fuzzyFilter(candidates, filter, (run) =>
    [run.title, run.command, commandSettings(run.command).title, ...changedFlags(run)].join(" "),
  );
}

export function groupRuns(runs: readonly Run[], now: DateTime): RunGroup[] {
  const groups: RunGroup[] = [];
  const pinned = runs.filter((run) => run.pinned);

  if (pinned.length > 0) {
    groups.push({ label: "Pinned", runs: pinned });
  }

  for (const run of runs) {
    if (run.pinned) {
      continue;
    }

    const label = dayLabel(run.createdAt, now);
    const group = groups.find((candidate) => candidate.label === label && candidate.label !== "Pinned");

    if (group === undefined) {
      groups.push({ label, runs: [run] });
    } else {
      group.runs.push(run);
    }
  }

  return groups;
}

export function changedFlags(run: Run): string[] {
  const flags = new Map(commandSettings(run.command).settings.map((spec) => [spec.key, spec.flag]));

  return run.changedSettings.map((key) => flags.get(key) ?? key);
}
