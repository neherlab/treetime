---
title: Generated files
description: The committed files that `just gen` writes, and their checks.
---

The JSON schemas of the CLI config and pipeline files, the contracts document `packages/app-contracts/contracts.json` with its TypeScript types and zod schemas, the setting catalog, the TypeScript declarations of the WebAssembly module, the CLI reference page of the docs site, the compiled UI messages, the design token outputs, and the index of the example data `data/index.json` are generated and committed. `dev/generated` lists each group of `just gen` with its files and sources. `just gen` regenerates them, and `just generated-check`, part of `check-all`, fails when a committed copy is stale. Never edit them by hand.

`just data-reindex` (group `data-index` of `dev/generated`) writes `data/index.json` from the files that `git ls-files data` lists, through the `generate-data-index` binary of `packages/app-cli`; run it after adding, removing, or changing a file in `data/`, because `just generated-check` fails on a stale index and the web app offers only the files that the index lists.

`just fixtures-check` checks the reference and golden-master test fixtures against `dev/registry/reference-files.toml`.
