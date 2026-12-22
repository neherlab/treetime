# One draft source describes the annotations of every alignment item

The draft of the settings form keeps one source entry per input slot (`UiDraft.sources`). The annotation slot has one entry, `sources.annotation`, while each alignment item can have its own annotation file. Every annotation drop overwrites this entry (`packages/app-ui/src/analysis/useAnnotationDrop.ts`), and `draftUploadPaths()` in `packages/app-ui/src/analysis/fileSelection.ts` counts the annotations of all items, and the annotations that the partition modes keep, as uploads of the pending run when this one entry says `origin: "upload"`.

## Impact

The release of unused uploads reads the origin of the last annotation that the user added, not the origin of each file. In a draft whose annotations come from different origins, for example a rerun whose item 1 keeps the annotation of the earlier run and an item 2 annotation that the user uploads:

- Removing the annotation of item 1 asks the server to release a file that is not an upload of the pending run; the server refuses, and the form shows the toast "An earlier upload cannot be removed"
- After a later annotation from a config file (`origin: "config"`), an uploaded annotation that no item uses any more stays in the run folder until the run starts or is discarded

A draft with one origin for all annotations, the usual case in the web app, is not affected.

## Required change

Record the origin per annotation file instead of per slot, for example a source entry per alignment item or a set of uploaded paths of the pending run, and let `draftUploadPaths()` count an annotation as an upload only when its own entry says so. The label of each annotation then also stays with its item.
