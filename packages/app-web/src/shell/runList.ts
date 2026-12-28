import type { WebCommand, RunSummary } from "@neherlab/app-contracts";
import { fuzzyFilter } from "@neherlab/app-ui/fuzzy";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import type { DateTime } from "luxon";

import { dayLabel } from "../format";

interface RunGroup {
  label: string;
  runs: RunSummary[];
}

export function listedRuns(runs: readonly RunSummary[], filter: string, command: WebCommand | null): RunSummary[] {
  const candidates = runs.filter((run) => run.status !== "created" && (command === null || run.command === command));

  return fuzzyFilter(candidates, filter, (run) =>
    [run.title, run.command, commandSettings(run.command).title, ...changedFlags(run)].join(" "),
  );
}

export function groupRuns(runs: readonly RunSummary[], now: DateTime): RunGroup[] {
  const groups: RunGroup[] = [];
  const pinned = runs.filter((run) => run.pinned);

  if (pinned.length > 0) {
    groups.push({ label: "Pinned", runs: pinned });
  }

  for (const run of runs) {
    if (run.pinned) {
      continue;
    }

    const label = dayLabel(run.created_at, now);
    const group = groups.find((candidate) => candidate.label === label && candidate.label !== "Pinned");

    if (group === undefined) {
      groups.push({ label, runs: [run] });
    } else {
      group.runs.push(run);
    }
  }

  return groups;
}

export function changedFlags(run: RunSummary): string[] {
  const flags = new Map(commandSettings(run.command).settings.map((spec) => [spec.key, spec.flag]));

  return run.changed_settings.map((key) => flags.get(key) ?? key);
}
