# One draft source describes the annotations of every alignment item

The draft of the new-analysis page keeps one source entry per input slot (`Draft.sources`). The annotation slot has one entry, `sources.annotation`, while each alignment item can have its own annotation file. Every annotation that the user attaches to an item replaces this entry with a source that holds only the new file (`fn useAnnotationUpload()` in `packages/app-web/src/analysis/useAnnotationDrop.ts`, through `setSource()` of `packages/app-web/src/store/draft.ts`).

## Evidence

- `fn keptFiles()` in `packages/app-web/src/store/draftSchema.ts` keeps the input Blobs that a source names and the annotations of the parked codings. After `setSource()` replaces `sources.annotation`, the attached annotation of an earlier item is named by no source, so the draft drops its Blob while the config of that item still names the file
- `fn restoredDraft()` in the same file decides from the origin of each source which files a restored draft drops. With one entry for all annotations, the origin of the last annotation decides for every item: a draft with an example annotation on item 1 and an attached annotation on item 2 lists only the last label as dropped and resets the annotation setting of every item

## Impact

A draft with two alignment items that each have an attached annotation file can lose the file of the first item: a run started from it lacks an input that its config names, and the run check reports the file as missing. The label of each annotation does not stay with its item.

> [!IMPORTANT]
> **Investigation required.** The loss of the first Blob follows from the code above and is not reproduced. Attach an annotation to item 1, then another to item 2, and check the input files of the draft and the result of Start.

## Required change

Record the source per annotation file instead of per slot, for example one source entry per alignment item, so that `keptFiles()` keeps every annotation that an item names and `restoredDraft()` decides for each file by its own origin.
