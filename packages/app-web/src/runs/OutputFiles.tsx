import type { Citation } from "@neherlab/app-contracts";
import { Alert, AlertDescription } from "@neherlab/design/ui/alert";
import { Button } from "@neherlab/design/ui/button";
import { Spinner } from "@neherlab/design/ui/spinner";
import { Table, TableBody, TableCell, TableHead, TableHeader, TableRow } from "@neherlab/design/ui/table";
import { Fragment, useCallback, useEffect, useRef, useState } from "react";
import Download from "~icons/lucide/download";
import FileArchive from "~icons/lucide/file-archive";

import { Panel } from "../components/Panel";
import { formatBytes } from "../format";
import { type ArchiveState, prepareArchive } from "../results/archive";
import { downloadBlob, downloadName, totalSize } from "../results/files";
import type { OutputBlob, Run } from "../store/runs";
import { useWorkers } from "../workers/context";

const IDLE: ArchiveState = { status: "idle" };

export function OutputFiles({ run, citation }: { run: Run; citation: Citation | undefined }) {
  const files = run.outputs;
  const perAlignment = files.some((file) => (file.alignment?.number ?? 0) > 1);

  return (
    <Panel
      title="Output files"
      hint={`${files.length} files, ${formatBytes(totalSize(files))}`}
      actions={<ArchiveButton key={run.id} run={run} />}
    >
      <Table>
        <TableHeader>
          <TableRow>
            <TableHead>File</TableHead>
            {perAlignment && <TableHead>Alignment</TableHead>}
            <TableHead>Contents</TableHead>
            <TableHead className="text-right">Size</TableHead>
            <TableHead>
              <span className="sr-only">Download</span>
            </TableHead>
          </TableRow>
        </TableHeader>
        <TableBody>
          {files.map((file) => (
            <FileRow key={file.path} file={file} perAlignment={perAlignment} />
          ))}
        </TableBody>
      </Table>
      {citation !== undefined && (
        <p className="text-muted-foreground border-t px-3.5 py-3 text-xs">
          Please cite: {citation.text}{" "}
          <a
            href={citation.url}
            target="_blank"
            rel="noopener noreferrer"
            className="text-primary font-bold underline-offset-4 hover:underline"
          >
            doi:{citation.doi}
          </a>
        </p>
      )}
    </Panel>
  );
}

function ArchiveButton({ run }: { run: Run }) {
  const { zip } = useWorkers();
  const [archive, setArchive] = useState<ArchiveState>(IDLE);
  const building = useRef<AbortController | undefined>(undefined);
  const url = useRef<string | undefined>(undefined);
  const name = downloadName(run.title, ".zip");

  useEffect(
    () => () => {
      building.current?.abort();

      if (url.current !== undefined) {
        URL.revokeObjectURL(url.current);
      }
    },
    [],
  );

  const build = useCallback(async () => {
    const controller = new AbortController();

    building.current = controller;
    setArchive({ status: "building" });

    const entries = run.outputs.map(({ path, blob }) => ({ name: path, blob }));
    const prepared = await prepareArchive(async () => zip(entries, controller.signal), URL, controller.signal);

    if (prepared.status === "ready") {
      if (controller.signal.aborted) {
        URL.revokeObjectURL(prepared.url);

        return;
      }

      url.current = prepared.url;
    }

    setArchive(prepared);
  }, [run.outputs, zip]);

  const onBuild = useCallback(() => void build(), [build]);

  if (archive.status === "ready") {
    return (
      <Button
        variant="outline"
        size="sm"
        nativeButton={false}
        render={<a href={archive.url} download={name} aria-label={`Download ${name}`} />}
      >
        <Download aria-hidden />
        Download {name} ({formatBytes(archive.size)})
      </Button>
    );
  }

  return (
    <div className="flex items-center gap-2">
      {archive.status === "failed" && (
        <Alert variant="destructive" className="py-1">
          <AlertDescription className="text-xs">The ZIP cannot be made: {archive.message}</AlertDescription>
        </Alert>
      )}
      <Button type="button" variant="outline" size="sm" onClick={onBuild} disabled={archive.status === "building"}>
        {archive.status === "building" ? <Spinner /> : <FileArchive aria-hidden />}
        {archive.status === "failed" ? "Try the ZIP again" : "Make a ZIP of all files"}
      </Button>
    </div>
  );
}

function FileRow({ file, perAlignment }: { file: OutputBlob; perAlignment: boolean }) {
  const onDownload = useCallback(() => {
    downloadBlob(file.blob, file.path.split("/").at(-1) ?? file.path);
  }, [file.blob, file.path]);

  return (
    <TableRow>
      <TableCell className="whitespace-normal">
        <code className="font-mono text-xs">
          {pathParts(file.path).map(({ start, text }) => (
            <Fragment key={start}>
              {start > 0 && <wbr />}
              {text}
            </Fragment>
          ))}
        </code>
      </TableCell>
      {perAlignment && (
        <TableCell className="text-xs">
          {file.alignment !== undefined && (
            <>
              {file.alignment.number} <code className="text-muted-foreground font-mono">{file.alignment.path}</code>
            </>
          )}
        </TableCell>
      )}
      <TableCell className="text-muted-foreground text-xs whitespace-normal">{file.description}</TableCell>
      <TableCell className="text-right text-xs">{formatBytes(file.blob.size)}</TableCell>
      <TableCell className="text-right">
        <Button type="button" variant="ghost" size="icon-sm" aria-label={`Download ${file.path}`} onClick={onDownload}>
          <Download aria-hidden />
        </Button>
      </TableCell>
    </TableRow>
  );
}

function pathParts(path: string): Array<{ start: number; text: string }> {
  return [...path.matchAll(/[^/.]*\/|\.?[^/.]+|\./gu)].map((match) => ({ start: match.index, text: match[0] }));
}
