import type { CheckConfigRequest, SparseConfig, WebCommand } from "@neherlab/app-contracts";
import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import { normalizeConfig } from "@neherlab/app-ui/settings/config";
import { sameJson } from "@neherlab/app-ui/settings/json";
import { useNavigate } from "@tanstack/react-router";
import { useCallback } from "react";

import type { DraftOrigin, DraftSource } from "../preferences/schema";
import { draftInputFiles, useDraftStore } from "../store/draft";
import type { InputFile } from "../store/runs";
import { useWorkers } from "../workers/context";
import { inputSources } from "./draftFiles";

export type ConfigLoadResult = { loaded: true; command: WebCommand } | UnloadedConfig;

export interface UnloadedConfig {
  loaded: false;
  stoppedBy: string | undefined;
  messages: string[];
}

export const SUPERSEDED: ConfigLoadResult = {
  loaded: false,
  stoppedBy: "a later choice of inputs replaced it",
  messages: [],
};

export const EDITED: ConfigLoadResult = {
  loaded: false,
  stoppedBy: "the form changed while the config was checked",
  messages: ["The form keeps the later edit."],
};

export function unloadedNotice(name: string, { stoppedBy, messages }: UnloadedConfig) {
  return {
    title: stoppedBy === undefined ? `${name} is not a valid config` : `Loading ${name} stopped: ${stoppedBy}`,
    description: messages.join("; "),
  };
}

export interface ConfigLoadOptions {
  keepInputs?: boolean;
  files?: { inputs: readonly InputFile[]; origin: DraftOrigin; data?: ReadonlyMap<string, string> };
  isCurrent?: () => boolean;
}

export function useConfigLoader() {
  const { query } = useWorkers();
  const navigate = useNavigate();

  return useCallback(
    async (
      text: string,
      fallbackCommand: WebCommand,
      { keepInputs = false, files, isCurrent }: ConfigLoadOptions = {},
    ): Promise<ConfigLoadResult> => {
      const { draft, files: draftFiles } = useDraftStore.getState();

      const request: CheckConfigRequest = {
        command: fallbackCommand,
        text,
        inputs: keepInputs ? inputSettings(draft.command, draft.config) : {},
      };

      const result = await query.call("checkConfig", request);

      if (result.status === "invalid") {
        return { loaded: false, stoppedBy: undefined, messages: result.messages };
      }

      if (isCurrent?.() === false) {
        return SUPERSEDED;
      }

      const latest = useDraftStore.getState();

      if (latest.draft !== draft) {
        return EDITED;
      }

      const command = result.command;
      const config = normalizeConfig(commandSettings(command).settings, result.config);
      const inputs = files?.inputs ?? (keepInputs ? draftInputFiles(draftFiles) : []);
      const loadedSources = inputSources(command, config, inputs, files?.origin ?? "file", files?.data);

      const sources: Record<string, DraftSource> = Object.fromEntries(
        Object.entries(loadedSources).map(([key, source]) => [
          key,
          previousSource(draft.sources[key], sameJson(config[key], draft.config[key])) ?? source,
        ]),
      );

      latest.load({ ...draft, command, config, sources }, [...draftInputFiles(draftFiles), ...inputs]);
      await navigate({ to: "/new" });

      return { loaded: true, command };
    },
    [navigate, query],
  );
}

function previousSource(previous: DraftSource | undefined, unchanged: boolean): DraftSource | undefined {
  return unchanged ? previous : undefined;
}

function inputSettings(command: WebCommand, config: SparseConfig): SparseConfig {
  return Object.fromEntries(
    commandSettings(command).settings.flatMap((spec) => {
      const value = config[spec.key];

      return spec.role === "input" && value !== undefined ? [[spec.key, value] as const] : [];
    }),
  );
}
