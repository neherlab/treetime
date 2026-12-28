import { type CheckConfigResponse, errorMessage, type SparseConfig, type WebCommand } from "@neherlab/app-contracts";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import { changedSpecs } from "@neherlab/app-ui/settings/config";
import { useToastManager } from "@neherlab/design/ui/toast";
import { useQueryClient } from "@tanstack/react-query";
import { useNavigate } from "@tanstack/react-router";
import { useCallback, useRef } from "react";

import { configCheckOptions, inputFactsOptions, namedInputs } from "../queries/hooks";
import { inputFactsRequest } from "../settings/inputs";
import { draftInputFiles, useDraftStore } from "../store/draft";
import { useRunStore } from "../store/runs";
import { useWorkers } from "../workers/context";
import { checkRequest } from "./draftCheck";

export function useStartRun(command: WebCommand) {
  const workers = useWorkers();
  const queryClient = useQueryClient();
  const navigate = useNavigate();
  const toasts = useToastManager();
  const starting = useRef(false);

  return useCallback(
    async (config: SparseConfig) => {
      if (starting.current) {
        return;
      }

      starting.current = true;

      try {
        const { files, draft, parked } = useDraftStore.getState();
        const inputs = draftInputFiles(files);
        const factsRequest = inputFactsRequest(command, config);

        const facts =
          factsRequest === null
            ? undefined
            : await queryClient.query(inputFactsOptions(workers.query, factsRequest, inputs));

        const check = await queryClient.query(configCheckOptions(workers.query, checkRequest(command, config, facts)));

        const blocked = blockedReason(check);

        if (blocked !== undefined) {
          toasts.add({ title: "The run cannot be started", description: blocked });

          return;
        }

        if (check.status !== "valid") {
          return;
        }

        const { start, appendEvent, succeed, fail } = useRunStore.getState();

        const id = start(
          {
            command: check.command,
            config: check.config,
            code: check.code,
            changedSettings: changedSpecs(commandSettings(command).settings, config).map((spec) => spec.key),
            inputs,
            sources: draft.sources,
            parked,
          },
          (runId) =>
            workers.runs.launch(
              { command: check.command, config: check.config, inputs: namedInputs(inputs) },
              {
                event: (event) => {
                  appendEvent(runId, event);
                },
                succeed: (outputs) => {
                  succeed(runId, outputs);
                },
                fail: (failure) => {
                  fail(runId, failure);
                },
              },
            ),
        );

        await navigate({ to: "/runs/$id/results", params: { id } });
      } catch (error: unknown) {
        toasts.add({ title: "The run cannot be started", description: errorMessage(error) });
      } finally {
        starting.current = false;
      }
    },
    [command, navigate, queryClient, toasts, workers],
  );
}

function blockedReason(check: CheckConfigResponse): string | undefined {
  if (check.status === "invalid") {
    return check.messages.join("; ");
  }

  const blocking = check.checks.filter((item) => item.level === "block");

  return blocking.length === 0 ? undefined : blocking.map((item) => item.text).join("; ");
}
