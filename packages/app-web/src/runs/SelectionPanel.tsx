import type { ResultTree } from "@neherlab/app-contracts";
import { Button } from "@neherlab/design/ui/button";
import { useNavigate } from "@tanstack/react-router";
import { cn } from "cn";
import { useCallback, useMemo } from "react";

import { Panel } from "../components/Panel";
import { formatLevel, yearDateText } from "../format";
import { useCladeInRuns } from "../queries/hooks";
import { listedRuns, type Run, useRunStore } from "../store/runs";
import { DateIntervals, type DateRow } from "./DateIntervals";
import type { TreeLink } from "./TreeWorkspace";

export function SelectionPanel({ run, tree, link }: { run: Run; tree: ResultTree; link: TreeLink }) {
  const root = tree.nodes[0];
  const node = link.focus ?? root;
  const navigate = useNavigate();
  const runs = useRunStore((state) => state.runs);

  const others = useMemo(
    () =>
      listedRuns(runs).filter(
        (other) => other.id !== run.id && other.command === "timetree" && other.status === "succeeded",
      ),
    [run.id, runs],
  );

  const { data: found, error } = useCladeInRuns(run, node?.name, others);
  const runId = run.id;
  const title = run.title;

  const open = useCallback((id: string) => void navigate({ to: "/runs/$id/results", params: { id } }), [navigate]);

  const rows = useMemo(() => {
    const current: DateRow[] =
      node?.date === undefined
        ? []
        : [{ id: runId, label: title, date: node.date, interval: node.date_interval ?? undefined, current: true }];

    return [
      ...current,
      ...(found?.matches ?? []).flatMap((match) =>
        match.date === undefined
          ? []
          : [
              {
                id: match.run,
                label: runs[match.run]?.title ?? match.title,
                date: match.date,
                interval: match.date_interval ?? undefined,
                current: false,
              },
            ],
      ),
    ];
  }, [found, node, runId, runs, title]);

  if (node === undefined) {
    return null;
  }

  const searched = found?.searched_runs ?? 0;
  const matched = rows.filter((row) => !row.current).length;
  const missing = searched - (found?.matches.length ?? 0);
  const interval = node.date_interval ?? undefined;
  const isTip = node.children.length === 0;

  return (
    <Panel
      title={isTip ? node.name : `Ancestor of ${node.tips} samples`}
      hint={
        link.focus === undefined || link.focus === root
          ? "Click a branch in the tree to zoom into its clade"
          : undefined
      }
      actions={
        link.zoomed ? (
          <Button type="button" variant="ghost" size="sm" onClick={link.reset}>
            Show the whole tree
          </Button>
        ) : undefined
      }
    >
      <dl className="grid grid-cols-[auto_1fr] gap-x-3 gap-y-1 px-3.5 py-3 text-sm">
        <dt className="text-muted-foreground">{isTip ? "Date in tree" : "Date"}</dt>
        <dd className="tabular-nums">{node.date === undefined ? "not dated" : yearDateText(node.date)}</dd>
        {interval !== undefined && (
          <>
            <dt className="text-muted-foreground">{formatLevel(interval.level)} interval</dt>
            <dd className="tabular-nums">
              {yearDateText(interval.lower)} to {yearDateText(interval.upper)} ({Math.round(interval.days)} days)
            </dd>
          </>
        )}
        {node.excluded === true && isTip && (
          <>
            <dt className="text-muted-foreground">Clock</dt>
            <dd className="text-warning font-bold">Excluded: no usable date or clock outlier</dd>
          </>
        )}
        <dt className="text-muted-foreground">Mutations</dt>
        <dd className="font-mono text-xs">
          {node.mutations.length === 0 ? "none on this branch" : node.mutations.join(" ")}
        </dd>
      </dl>
      {error !== null && (
        <p role="alert" className="text-destructive border-t px-3.5 py-3 text-xs">
          The other runs cannot be searched: {error.message}
        </p>
      )}
      {(found?.unreadable_runs ?? []).length > 0 && (
        <ul className="text-warning border-t px-3.5 py-3 text-xs">
          {found?.unreadable_runs.map((unreadable) => (
            <li key={unreadable.run}>
              The tree of {runs[unreadable.run]?.title ?? unreadable.run} cannot be read: {unreadable.message}
            </li>
          ))}
        </ul>
      )}
      {searched > 0 && (
        <div className="border-t px-3.5 py-3">
          {matched > 0 && (
            <>
              <p className="text-sm font-bold">
                Date of this {isTip ? "sample" : "clade"} in {matched} other time tree {matched === 1 ? "run" : "runs"}
              </p>
              <p className="text-muted-foreground mt-0.5 mb-2 text-xs">
                Runs whose tree has a node with the same set of samples below it. Click a run to open it.
              </p>
              <DateIntervals rows={rows} onOpen={open} />
            </>
          )}
          {missing > 0 && (
            <p className={cn("text-muted-foreground text-xs", matched > 0 && "mt-2")}>
              {absentText(missing, searched, isTip)}
            </p>
          )}
        </div>
      )}
    </Panel>
  );
}

function absentText(missing: number, searched: number, isTip: boolean): string {
  const what = isTip ? "this sample" : "a node with this set of samples below it";

  if (missing === searched) {
    return `No other time tree run has ${what} (${searched} searched).`;
  }

  return `${missing} other time tree ${missing === 1 ? "run lacks" : "runs lack"} ${what}.`;
}
