import { useNavigate } from "@tanstack/react-router";
import { useCallback } from "react";

import { inputSources } from "../analysis/draftFiles";
import { rerunConfig } from "../settings/rerun";
import { useDraftStore } from "../store/draft";
import type { Run } from "../store/runs";

export function useRerun(run: Run): () => void {
  const navigate = useNavigate();

  return useCallback(() => {
    const config = rerunConfig(run);
    const { draft, load } = useDraftStore.getState();

    load(
      {
        ...draft,
        command: run.command,
        config,
        sources: inputSources(run.command, config, run.inputs, "file"),
      },
      run.inputs,
      { title: run.title, command: run.command },
    );
    void navigate({ to: "/new" });
  }, [navigate, run]);
}
