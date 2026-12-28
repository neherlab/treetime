import { Button } from "@neherlab/design/ui/button";
import { useCallback } from "react";
import { useDropzone } from "react-dropzone";
import Paperclip from "~icons/lucide/paperclip";
import X from "~icons/lucide/x";

import { formatBytes } from "../format";
import { useDraftStore } from "../store/draft";
import { templateFiles, useInputActions } from "./useInputActions";

export function TemplateFiles({ settingKey, label }: { settingKey: string; label: string }) {
  const actions = useInputActions();
  const source = useDraftStore((state) => state.draft.sources[settingKey]);
  const files = useDraftStore((state) => state.files);
  const attached = templateFiles(source, files);

  const onDropAccepted = useCallback(
    (selected: File[]) => actions.attachTemplateFiles(settingKey, selected),
    [actions, settingKey],
  );

  const dialog = useDropzone({ multiple: true, noClick: true, noKeyboard: true, onDropAccepted });
  const onChoose = useCallback(() => dialog.open(), [dialog]);

  return (
    <div {...dialog.getRootProps({ className: "grid min-w-0 gap-1.5" })}>
      <input {...dialog.getInputProps({ "aria-label": `Files of ${label}` })} />
      {attached.length === 0 ? (
        <p className="text-muted-foreground text-xs">
          No files attached. Name each file by the template, such as F.fasta.xz for {"{cds}"}.fasta.xz and the CDS F.
        </p>
      ) : (
        <ul aria-label={`Files of ${label}`} className="grid gap-1">
          {attached.map((file) => (
            <TemplateFile key={file.name} settingKey={settingKey} name={file.name} size={file.blob.size} />
          ))}
        </ul>
      )}
      <Button type="button" variant="outline" size="sm" className="justify-self-start" onClick={onChoose}>
        <Paperclip aria-hidden />
        Attach files
      </Button>
    </div>
  );
}

function TemplateFile({ settingKey, name, size }: { settingKey: string; name: string; size: number }) {
  const { removeTemplateFile } = useInputActions();
  const onRemove = useCallback(() => removeTemplateFile(settingKey, name), [name, removeTemplateFile, settingKey]);

  return (
    <li className="flex min-w-0 items-center gap-2 text-xs">
      <code className="min-w-0 truncate font-mono" title={name}>
        {name}
      </code>
      <span className="text-muted-foreground">{formatBytes(size)}</span>
      <Button type="button" variant="ghost" size="icon-sm" aria-label={`Remove ${name}`} onClick={onRemove}>
        <X aria-hidden />
      </Button>
    </li>
  );
}
