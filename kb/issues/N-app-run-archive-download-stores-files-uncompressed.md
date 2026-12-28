# The downloaded run archive stores its files uncompressed

The web app builds the ZIP of all outputs of a run in its ZIP worker with client-zip, which stores every entry without compression unless its `compress` option is set. The saved archive is as large as the outputs: the `sc2/5100` timetree archive is about 158 MB, most of it the reconstructed alignment.

## Evidence

- `fn zipOutputs()` in [packages/app-web/src/results/archive.ts](../../packages/app-web/src/results/archive.ts) calls `downloadZip()` without options
- The README of client-zip 2.6.0 (the pinned version): "By default, client-zip stores files without compression. Set `compress: true` in the *options* argument to compress every file with the DEFLATE method, using the browser's own `CompressionStream("deflate-raw")`"; `compress` also takes MIME types and regular expressions, so already compressed inputs such as `.xz` or `.zst` files can stay stored

> [!IMPORTANT]
> **Decision required.** Options: deflate the text outputs (FASTA, Newick, JSON, TSV) with `compress` set to a list of their types, which costs CPU time in the ZIP worker and needs `CompressionStream` (Chrome and Edge 103, Firefox 113, Safari 16.4); or keep stored entries and accept saved archives as large as the outputs. Evidence: the size above, measured with stored entries; the time to deflate a large archive in the worker is not measured.

## Validation

- The saved archive of a run matches the chosen compression, and every entry unpacks to the bytes of its output file
