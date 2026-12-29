# The TypeScript generator of the contracts is pinned to a prerelease

`packages/app-contracts/package.json` pins `@hey-api/openapi-ts` to `0.0.0-next-20260824173136`. The stable release `0.99.0` calls the TypeScript compiler API (`ts.SyntaxKind`), which the native TypeScript 7 of the workspace does not provide, so `just gen ts-client` fails with it. The prerelease has no TypeScript peer and runs.

Advisory GHSA-hhx9-57xq-r5rw (fixed in `0.97.3`) concerns the generated HTTP client template; the generator config (`packages/app-contracts/openapi-ts.config.ts`) runs only the `@hey-api/typescript` and `zod` plugins, so no code from that template is generated. Audit tools still name the pinned version, because `0.0.0-next-*` sorts below `0.97.3`.

## Fix direction

Move to the first stable release that runs with TypeScript 7, vetted with the supply-chain rules of the project, and regenerate with `just gen ts-client`.
