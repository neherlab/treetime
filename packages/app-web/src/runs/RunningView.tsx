import { Button } from "@neherlab/design/ui/button";
import { Progress, ProgressLabel, ProgressValue } from "@neherlab/design/ui/progress";
import { Table, TableBody, TableCell, TableHead, TableHeader, TableRow } from "@neherlab/design/ui/table";
import { useCallback, useState } from "react";

import { OptionToggle } from "../components/OptionToggle";
import { Panel } from "../components/Panel";
import { formatRate } from "../format";
import { nonFiniteLabel } from "../results/numbers";
import type { IterationPoint, LogFilter, RunProgress } from "../results/progress";
import { type Run, useRunStore } from "../store/runs";
import { RateTrace } from "./RateTrace";
import { StageLog } from "./StageLog";

const LIVE_FILTERS: ReadonlyArray<{ value: LogFilter; label: string }> = [
  { value: "all", label: "All" },
  { value: "warnings", label: "Warnings" },
];

export function RunningView({ run, progress }: { run: Run; progress: RunProgress }) {
  const [filter, setFilter] = useState<LogFilter>("all");
  const percent = Math.round(Math.min(1, Math.max(0, progress.fraction)) * 100);

  return (
    <div className="grid gap-4 @3xl:grid-cols-[minmax(0,1fr)_26rem]">
      <StageLog
        progress={progress}
        filter={filter}
        query=""
        hint="Open stages follow new lines until you scroll up"
        actions={<OptionToggle label="Log filter" value={filter} onChange={setFilter} options={LIVE_FILTERS} />}
      />
      <div className="grid content-start gap-4">
        <Panel title="Progress" hint={progress.message === "" ? undefined : progress.message}>
          <div className="p-3.5">
            <Progress value={percent} aria-label="Run progress">
              <ProgressLabel className="sr-only">Run progress</ProgressLabel>
              <ProgressValue />
            </Progress>
          </div>
        </Panel>
        {progress.iterations.length > 0 && <IterationPanel iterations={progress.iterations} />}
        {run.status === "running" && <CancelButton id={run.id} />}
      </div>
    </div>
  );
}

function IterationPanel({ iterations }: { iterations: readonly IterationPoint[] }) {
  return (
    <Panel figure title="Clock rate by iteration" hint={latestCaption(iterations.at(-1))}>
      <RateTrace iterations={iterations} />
      <Table className="text-xs">
        <TableHeader>
          <TableRow>
            <TableHead>Iteration</TableHead>
            <TableHead className="text-right">Rate</TableHead>
            <TableHead className="text-right">max Δt</TableHead>
            <TableHead className="text-right">rms Δt</TableHead>
            <TableHead className="text-right">log L</TableHead>
          </TableRow>
        </TableHeader>
        <TableBody>
          {iterations.map((point) => (
            <TableRow key={point.iteration}>
              <TableCell>{point.iteration}</TableCell>
              <NumberCell value={point.clockRate} format={formatRate} />
              <NumberCell value={point.maxTimeChange} format={fixed4} />
              <NumberCell value={point.rmsTimeChange} format={fixed4} />
              <NumberCell value={point.logLhTime} format={fixed1} />
            </TableRow>
          ))}
        </TableBody>
      </Table>
    </Panel>
  );
}

function NumberCell({ value, format }: { value: number | undefined; format: (value: number) => string }) {
  if (value === undefined) {
    return <TableCell className="text-muted-foreground text-right">-</TableCell>;
  }

  return Number.isFinite(value) ? (
    <TableCell className="text-right">{format(value)}</TableCell>
  ) : (
    <TableCell className="text-destructive text-right font-bold" title="Not a finite number">
      {nonFiniteLabel(value)}
    </TableCell>
  );
}

function CancelButton({ id }: { id: string }) {
  const stop = useRunStore((state) => state.stop);

  const onCancel = useCallback(() => {
    stop(id);
  }, [id, stop]);

  return (
    <Button type="button" variant="destructive" onClick={onCancel}>
      Cancel run
    </Button>
  );
}

function latestCaption(last: IterationPoint | undefined): string | undefined {
  if (last === undefined) {
    return undefined;
  }

  const rate = `Latest ${formatNumber(last.clockRate, formatRate)}`;

  return last.rSquared === undefined ? rate : `${rate}, R² ${formatNumber(last.rSquared, fixed3)}`;
}

function formatNumber(value: number, format: (value: number) => string): string {
  return Number.isFinite(value) ? format(value) : nonFiniteLabel(value);
}

function fixed4(value: number): string {
  return value.toFixed(4);
}

function fixed3(value: number): string {
  return value.toFixed(3);
}

function fixed1(value: number): string {
  return value.toFixed(1);
}
