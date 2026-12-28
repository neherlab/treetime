import type { AppCommand } from "@neherlab/app-contracts";
import { configCheck, inputsCheck, runConfig as resolveRunConfig, runsList } from "@neherlab/app-contracts/client";
import { RUN_HOTKEY } from "@neherlab/app-ui/hotkeys";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import { changedSpecs, normalizeConfig } from "@neherlab/app-ui/settings/config";
import { Button } from "@neherlab/design/ui/button";
import { useHotkey } from "@tanstack/react-hotkeys";
import { useDebouncedValue } from "@tanstack/react-pacer";
import { keepPreviousData } from "@tanstack/react-query";
import { useCallback, useEffect, useMemo, useState } from "react";
import { FormProvider, useForm, useWatch } from "react-hook-form";
import RotateCcw from "~icons/lucide/rotate-ccw";

import { useApi } from "../api/hooks";
import { draftBuildsTree } from "../buildMemory/buildMemory";
import { BuildMemoryWarning } from "../buildMemory/BuildMemoryWarning";
import { PageHeading, PageShell } from "../components/PageShell";
import { COMMAND_VERBS } from "../settings/commands";
import { inputFactsRequest } from "../settings/inputs";
import { useDraftStore } from "../store/draft";
import { ChecksPanel } from "./ChecksPanel";
import { CodePanel } from "./CodePanel";
import { CommandCards } from "./CommandCards";
import { configResolver } from "./configResolver";
import { fromFormConfig, toFormConfig, type FormConfig } from "./formValues";
import { InputsSection } from "./InputsSection";
import { annotationRead, checkFailures, PartitionViewContext, previewFresh } from "./partitionView";
import { SettingsPanel } from "./SettingsPanel";
import { useStartRun } from "./useStartRun";

const CHECK_DEBOUNCE = { wait: 400 };

export function DraftForm({ command }: { command: AppCommand }) {
  const specs = commandSettings(command).settings;
  const [initial] = useState(() => normalizeConfig(specs, useDraftStore.getState().draft.config));

  const form = useForm<FormConfig>({
    defaultValues: toFormConfig(initial),
    resolver: configResolver(command),
    mode: "onChange",
  });

  const setConfig = useDraftStore((state) => state.setConfig);
  const epoch = useDraftStore((state) => state.epoch);
  const watched = useWatch({ control: form.control });

  const config = useMemo(() => normalizeConfig(specs, fromFormConfig(watched)), [specs, watched]);

  const [settled] = useDebouncedValue(config, CHECK_DEBOUNCE);
  const factsRequest = useMemo(() => inputFactsRequest(command, settled), [command, settled]);

  const {
    data: facts,
    isPlaceholderData: factsPending,
    error: factsError,
  } = useApi((context) => inputsCheck({ ...context, body: factsRequest ?? { command, config: {} } }), {
    enabled: factsRequest !== null,
    placeholderData: keepPreviousData,
    staleTime: 30_000,
  });

  const {
    data: check,
    isPlaceholderData: checkPending,
    error: checkError,
  } = useApi(
    (context) => {
      const text = JSON.stringify(settled);

      return configCheck({
        ...context,
        body: facts === undefined ? { command, text } : { command, text, input_facts: facts },
      });
    },
    { placeholderData: keepPreviousData, staleTime: Infinity },
  );

  const { data: runConfig } = useApi(
    (context) => resolveRunConfig({ ...context, body: { command, config: settled } }),
    { placeholderData: keepPreviousData, staleTime: 10_000 },
  );

  const { data: runList } = useApi((context) => runsList(context));
  const startRun = useStartRun(command);

  useEffect(
    () =>
      form.subscribe({
        formState: { values: true },
        callback: ({ values }) => setConfig(fromFormConfig(values)),
      }),
    [form, setConfig],
  );

  const checks = check?.checks;
  const checked = check === undefined || checkPending ? undefined : settled;
  const failures = useMemo(() => checkFailures({ factsError, checkError }), [checkError, factsError]);

  const partitionView = useMemo(
    () => ({
      facts,
      preview: check?.partitions,
      fresh: previewFresh({ checked, current: config, checkPending, factsPending }),
      failed: failures.length > 0,
      annotationRead: annotationRead(config),
    }),
    [check, checkPending, checked, config, facts, factsPending, failures],
  );

  const code = runConfig?.status === "valid" ? runConfig.code : null;

  const configHash = runConfig?.status === "valid" ? runConfig.config_hash : undefined;

  const duplicate = useMemo(
    () =>
      configHash === undefined
        ? undefined
        : runList?.runs.find((run) => run.status === "ok" && run.command === command && run.config_hash === configHash),
    [command, configHash, runList],
  );

  const changed = changedSpecs(specs, config);

  const submit = useMemo(
    () => form.handleSubmit((values) => startRun(normalizeConfig(specs, fromFormConfig(values)))),
    [form, specs, startRun],
  );

  const onSubmit = useCallback((event: React.SubmitEvent) => void submit(event), [submit]);

  useHotkey(RUN_HOTKEY, () => void submit());

  return (
    <PageShell className="max-w-[92.5rem]">
      <PageHeader />
      <FormProvider {...form}>
        <PartitionViewContext value={partitionView}>
          <form
            noValidate
            onSubmit={onSubmit}
            className="grid grid-cols-[minmax(0,1fr)] items-start gap-5 @4xl:grid-cols-[minmax(0,1fr)_25rem]"
          >
            <div className="grid grid-cols-[minmax(0,1fr)] gap-6">
              <Step number={1} title="Analysis">
                <CommandCards command={command} config={config} />
              </Step>
              <Step number={2} title="Data">
                <InputsSection command={command} facts={facts} checked={factsError === null} />
              </Step>
              <Step
                number={3}
                title="Settings"
                hint={changed.length === 0 ? "All defaults" : `${changed.length} changed`}
              >
                <SettingsPanel
                  command={command}
                  config={config}
                  checks={checks}
                  reported={check?.choices}
                  checked={checked}
                />
              </Step>
            </div>
            <aside className="grid gap-4 @4xl:sticky @4xl:top-5">
              <BuildMemoryWarning scope={`draft-${epoch}`} buildsTree={draftBuildsTree(command, config)} />
              <CodePanel command={command} code={code} />
              <ChecksPanel checks={checks} failures={failures} duplicate={duplicate} verb={COMMAND_VERBS[command]} />
            </aside>
          </form>
        </PartitionViewContext>
      </FormProvider>
    </PageShell>
  );
}

function PageHeader() {
  const fromRunId = useDraftStore((state) => state.draft.from_run_id);
  const command = useDraftStore((state) => state.draft.command);
  const reset = useDraftStore((state) => state.reset);
  const { data: runList } = useApi((context) => runsList(context));
  const fromRun = runList?.runs.find((run) => run.id === fromRunId);
  const fromTitle = fromRun?.title ?? fromRunId ?? "";
  const resetForm = useCallback(() => reset(command), [command, reset]);
  const otherCommand = fromRun !== undefined && fromRun.command !== command;

  return (
    <PageHeading
      title={fromRunId === undefined || otherCommand ? "New analysis" : "Edit and run again"}
      description={pageDescription(fromRunId === undefined, otherCommand, fromTitle)}
      actions={
        <Button type="button" variant="ghost" onClick={resetForm}>
          <RotateCcw aria-hidden />
          Reset form
        </Button>
      }
    />
  );
}

function pageDescription(fresh: boolean, otherCommand: boolean, fromTitle: string): string {
  if (fresh) {
    return "Choose an analysis, add the data, check the settings, run.";
  }

  return otherCommand
    ? `Inputs and shared settings copied from "${fromTitle}". The original run stays unchanged.`
    : `Settings copied from "${fromTitle}". The original run stays unchanged.`;
}

function Step({
  number,
  title,
  hint,
  children,
}: {
  number: number;
  title: string;
  hint?: string;
  children: React.ReactNode;
}) {
  return (
    <section aria-labelledby={`step-${number}`} className="@container grid gap-2.5">
      <div className="flex items-baseline gap-2.5 border-b pb-1.5">
        <span className="text-primary font-mono text-sm font-bold" aria-hidden>
          {String(number).padStart(2, "0")}
        </span>
        <h2 id={`step-${number}`} className="font-heading text-base font-bold">
          {title}
        </h2>
        {hint !== undefined && <span className="text-muted-foreground text-sm">{hint}</span>}
      </div>
      {children}
    </section>
  );
}
