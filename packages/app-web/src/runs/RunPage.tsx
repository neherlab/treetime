import type { AuspiceDocument, RunResults, RunView } from "@neherlab/app-contracts";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import { Alert, AlertDescription, AlertTitle } from "@neherlab/design/ui/alert";
import { Badge } from "@neherlab/design/ui/badge";
import { Button } from "@neherlab/design/ui/button";
import { NativeSelect, NativeSelectOption } from "@neherlab/design/ui/native-select";
import { Tabs, TabsContent, TabsList, TabsTrigger } from "@neherlab/design/ui/tabs";
import { Link, Outlet, useChildMatches, useNavigate } from "@tanstack/react-router";
import { DateTime } from "luxon";
import { createContext, use, useCallback, useMemo } from "react";
import Pin from "~icons/lucide/pin";
import PinOff from "~icons/lucide/pin-off";
import RotateCcw from "~icons/lucide/rotate-ccw";

import { runBuildsTree } from "../buildMemory/buildMemory";
import { BuildMemoryWarning } from "../buildMemory/BuildMemoryWarning";
import { LoadingState, PageShell } from "../components/PageShell";
import { formatDuration } from "../format";
import { useRunView as useRunResults, useVersionInfo } from "../queries/hooks";
import { countWarnings, runProgress, runWarnings, type RunProgress } from "../results/progress";
import { StatusIcon, statusLabel } from "../shell/StatusIcon";
import { listedRuns, type Run, runDurationSeconds, type RunStatus, useRunStore } from "../store/runs";
import { AncestralResultsView } from "./AncestralResultsView";
import { ClockResultsView } from "./ClockResultsView";
import { LogTab } from "./LogTab";
import { OutputFiles } from "./OutputFiles";
import { RunningView } from "./RunningView";
import { RunTitle } from "./RunTitle";
import { RunWarnings } from "./RunWarnings";
import { SettingsTab } from "./SettingsTab";
import { SubstitutionModels } from "./SubstitutionModels";
import { TimetreeResultsView } from "./TimetreeResultsView";
import { TreeOnlyResults } from "./TreeOnlyResults";
import type { TreeData } from "./TreeView";
import { useRerun } from "./useRerun";

const TABS = [
  { label: "Results", to: "/runs/$id/results" },
  { label: "Settings", to: "/runs/$id/settings" },
  { label: "Log", to: "/runs/$id/log" },
] as const;

const LOG_TAB = "/runs/$id/log";

const RunContext = createContext<RunTabView | undefined>(undefined);

export function RunPage({ id }: { id: string }) {
  const run = useRunStore((state) => state.runs[id]);
  const progress = useMemo(() => (run === undefined ? undefined : runProgress(run)), [run]);
  const tab = useChildMatches({ select: (matches) => matches.at(0)?.fullPath });

  const view = useMemo(
    () => (run === undefined || progress === undefined ? undefined : { run, progress }),
    [progress, run],
  );

  if (run === undefined || progress === undefined) {
    return (
      <PageShell>
        <Alert variant="destructive">
          <AlertTitle>This tab has no run {id}</AlertTitle>
          <AlertDescription>
            Runs live in the tab that started them and end when the tab closes or reloads.
          </AlertDescription>
        </Alert>
      </PageShell>
    );
  }

  const warnings = countWarnings(progress.entries);

  return (
    <PageShell>
      <RunHeader run={run} />
      <Tabs value={tab} className="gap-4">
        <TabsList variant="line" aria-label="Run views" className="border-b">
          {TABS.map((entry) => (
            <TabsTrigger
              key={entry.to}
              value={entry.to}
              nativeButton={false}
              render={<Link to={entry.to} params={{ id }} />}
            >
              {entry.label}
              {entry.to === LOG_TAB && warnings > 0 && (
                <Badge variant="outline" className="text-warning border-warning/40">
                  {warnings} {warnings === 1 ? "warning" : "warnings"}
                </Badge>
              )}
            </TabsTrigger>
          ))}
        </TabsList>
        <TabsContent value={tab}>
          <RunContext value={view}>
            <Outlet />
          </RunContext>
        </TabsContent>
      </Tabs>
    </PageShell>
  );
}

export function RunResultsTab() {
  const { run, progress } = useRunView();

  if (run.status === "running") {
    return (
      <div className="grid gap-4">
        <BuildMemoryWarning scope={`run-${run.id}`} buildsTree={runBuildsTree(run)} />
        <RunWarnings warnings={runWarnings(run.events)} />
        <RunningView run={run} progress={progress} />
      </div>
    );
  }

  if (run.status !== "succeeded") {
    return <EndedRun run={run} progress={progress} />;
  }

  return <FinishedResults run={run} />;
}

export function RunSettingsTab() {
  const { run } = useRunView();

  return <SettingsTab run={run} />;
}

export function RunLogTab() {
  const { progress } = useRunView();

  return <LogTab progress={progress} />;
}

interface RunTabView {
  run: Run;
  progress: RunProgress;
}

function useRunView(): RunTabView {
  const view = use(RunContext);

  if (view === undefined) {
    throw new Error("A run tab renders only inside the run page");
  }

  return view;
}

function FinishedResults({ run }: { run: Run }) {
  const { data: view, error } = useRunResults(run);

  return (
    <div className="grid gap-4">
      <RunWarnings warnings={runWarnings(run.events)} />
      <ReadResults run={run} view={view} error={error} />
      <OutputFiles run={run} citation={view?.results.citation} />
    </div>
  );
}

function ReadResults({ run, view, error }: { run: Run; view: RunView | undefined; error: Error | null }) {
  if (error !== null) {
    return (
      <Alert variant="destructive">
        <AlertTitle>The outputs of the run cannot be read</AlertTitle>
        <AlertDescription>{error.message}</AlertDescription>
      </Alert>
    );
  }

  if (view === undefined) {
    return <LoadingState text="Reading the outputs" />;
  }

  return <ResultViews run={run} results={view.results} document={view.auspice} />;
}

function ResultViews({
  run,
  results,
  document,
}: {
  run: Run;
  results: RunResults;
  document: AuspiceDocument | undefined;
}) {
  const tree = useMemo<TreeData | undefined>(
    () =>
      results.tree === undefined || document === undefined
        ? undefined
        : { document, tree: results.tree, run: { id: run.id, title: run.title, command: run.command } },
    [document, run.command, run.id, run.title, results],
  );

  return (
    <>
      {results.problems.length > 0 && (
        <Alert variant="destructive">
          <AlertTitle>Some outputs cannot be read</AlertTitle>
          <AlertDescription>
            <ul className="list-disc pl-5">
              {results.problems.map((problem) => (
                <li key={problem.path}>
                  <code className="font-mono text-xs">{problem.path}</code>: {problem.message}
                </li>
              ))}
            </ul>
          </AlertDescription>
        </Alert>
      )}
      {results.tree_alignment !== undefined && (
        <Alert>
          <AlertDescription>
            The tree shows the Auspice file of alignment {results.tree_alignment.number} (
            <code className="font-mono text-xs">{results.tree_alignment.path}</code>). The output files hold one Auspice
            file per alignment file.
          </AlertDescription>
        </Alert>
      )}
      <CommandResults run={run} results={results} tree={tree} />
      {results.models.models.length > 0 && <SubstitutionModels run={run} models={results.models} />}
    </>
  );
}

function CommandResults({ run, results, tree }: { run: Run; results: RunResults; tree: TreeData | undefined }) {
  const view = results.results;

  if (view.command === "timetree") {
    return <TimetreeResultsView run={run} data={view.data} tree={tree} />;
  }

  if (view.command === "clock") {
    return <ClockResultsView run={run} data={view.data} tree={tree} />;
  }

  if (view.command === "ancestral") {
    return <AncestralResultsView run={run} data={view.data} tree={tree} />;
  }

  return <TreeOnlyResults run={run} data={view.data} tree={tree} />;
}

function EndedRun({ run, progress }: { run: Run; progress: RunProgress }) {
  const rerun = useRerun(run);
  const error = run.failure;

  return (
    <div className="grid gap-4">
      <Alert variant="destructive">
        <AlertTitle>{ENDED_TITLES[run.status]}</AlertTitle>
        <AlertDescription className="grid gap-2">
          {error !== undefined && (
            <>
              <p>{error.message}</p>
              {error.causes.length > 0 && (
                <ul className="list-disc pl-5">
                  {error.causes.map((cause) => (
                    <li key={cause}>{cause}</li>
                  ))}
                </ul>
              )}
            </>
          )}
          <p className="text-muted-foreground">
            The progress and log below show the run up to the point where it stopped.
          </p>
          <Button type="button" variant="outline" size="sm" className="justify-self-start" onClick={rerun}>
            <RotateCcw aria-hidden />
            Edit and run again
          </Button>
        </AlertDescription>
      </Alert>
      <RunWarnings warnings={runWarnings(run.events)} />
      <RunningView run={run} progress={progress} />
    </div>
  );
}

const ENDED_TITLES: Readonly<Record<RunStatus, string>> = {
  running: "The run is still running",
  succeeded: "The run finished",
  failed: "The run failed",
  cancelled: "The run was cancelled",
};

function RunHeader({ run }: { run: Run }) {
  const navigate = useNavigate();
  const rerun = useRerun(run);
  const runs = useRunStore((state) => state.runs);
  const setPinned = useRunStore((state) => state.setPinned);
  const { data: version } = useVersionInfo();
  const created = DateTime.fromISO(run.createdAt);
  const duration = runDurationSeconds(run);

  const comparable = useMemo(
    () => listedRuns(runs).filter((other) => other.id !== run.id && other.status === "succeeded"),
    [run.id, runs],
  );

  const onTogglePin = useCallback(() => {
    setPinned(run.id, !run.pinned);
  }, [run.id, run.pinned, setPinned]);

  const onCompare = useCallback(
    (event: React.ChangeEvent<HTMLSelectElement>) => {
      const other = event.target.value;

      if (other !== "") {
        void navigate({ to: "/compare/$a/$b", params: { a: run.id, b: other } });
      }
    },
    [navigate, run.id],
  );

  return (
    <header className="flex flex-wrap items-start gap-4">
      <div className="grid min-w-0 gap-1">
        <RunTitle run={run} />
        <p className="text-muted-foreground flex flex-wrap items-center gap-x-3 gap-y-1 text-sm">
          <span className="text-foreground inline-flex items-center gap-1.5 font-bold">
            <StatusIcon status={run.status} />
            {statusLabel(run.status)}
          </span>
          <span>{commandSettings(run.command).title}</span>
          <span>{created.toFormat("d LLL yyyy, HH:mm")}</span>
          {duration !== undefined && <span>{formatDuration(duration)}</span>}
          {version !== undefined && <span>TreeTime {version.version}</span>}
        </p>
      </div>
      <div className="ml-auto flex flex-wrap items-center gap-1.5">
        {comparable.length > 0 && (
          <NativeSelect size="sm" aria-label="Compare with another run" value="" onChange={onCompare} className="w-44">
            <NativeSelectOption value="">Compare with...</NativeSelectOption>
            {comparable.map((other) => (
              <NativeSelectOption key={other.id} value={other.id}>
                {other.title}
              </NativeSelectOption>
            ))}
          </NativeSelect>
        )}
        <Button type="button" variant="ghost" size="sm" onClick={onTogglePin}>
          {run.pinned ? <PinOff aria-hidden /> : <Pin aria-hidden />}
          {run.pinned ? "Unpin" : "Pin"}
        </Button>
        <Button type="button" variant="outline" size="sm" onClick={rerun}>
          <RotateCcw aria-hidden />
          Edit and run again
        </Button>
      </div>
    </header>
  );
}
