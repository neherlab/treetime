import { Button } from "@neherlab/design/ui/button";
import { Input } from "@neherlab/design/ui/input";
import { useCallback, useRef, useState } from "react";
import Pencil from "~icons/lucide/pencil";

import { type Run, useRunStore } from "../store/runs";

export function RunTitle({ run }: { run: Run }) {
  const [draft, setDraft] = useState<string | null>(null);
  const settled = useRef(true);

  const rename = useRunStore((state) => state.rename);

  const startEditing = useCallback(() => {
    settled.current = false;
    setDraft(run.title);
  }, [run.title]);

  const cancel = useCallback(() => {
    settled.current = true;
    setDraft(null);
  }, []);

  const save = useCallback(() => {
    if (settled.current) {
      return;
    }

    settled.current = true;
    const title = draft?.trim() ?? "";
    setDraft(null);

    if (title === "" || title === run.title) {
      return;
    }

    rename(run.id, title);
  }, [draft, run.id, run.title, rename]);

  const onChange = useCallback((event: React.ChangeEvent<HTMLInputElement>) => setDraft(event.target.value), []);

  const focusInput = useCallback((input: HTMLInputElement | null) => {
    input?.focus();
    input?.select();
  }, []);

  const onBlur = useCallback(() => save(), [save]);

  const onKeyDown = useCallback(
    (event: React.KeyboardEvent<HTMLInputElement>) => {
      if (event.key === "Enter") {
        event.preventDefault();
        save();
      } else if (event.key === "Escape") {
        event.preventDefault();
        cancel();
      }
    },
    [cancel, save],
  );

  if (draft !== null) {
    return (
      <Input
        type="text"
        aria-label="Run title"
        value={draft}
        onChange={onChange}
        ref={focusInput}
        onBlur={onBlur}
        onKeyDown={onKeyDown}
        className="font-heading h-9 text-xl font-bold md:text-xl"
      />
    );
  }

  return (
    <div className="flex items-center gap-1">
      <h1 className="font-heading text-2xl leading-tight font-bold">{run.title}</h1>
      <Button
        type="button"
        variant="ghost"
        size="icon-sm"
        onClick={startEditing}
        aria-label="Rename the run"
        title="Rename"
      >
        <Pencil aria-hidden />
      </Button>
    </div>
  );
}
