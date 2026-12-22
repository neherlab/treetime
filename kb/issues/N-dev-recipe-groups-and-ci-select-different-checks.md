# Local and CI recipes select different checks

The [justfile](../../justfile) includes `hawk` in `check-all`. The [pull request workflow](../../.github/workflows/cli.yml) omits its group. The routine and full check lists also repeat parts of the lint and test lists. No recipe runs only the checks that `check-all` adds to `check`. `just check-group typescript` runs the TypeScript lints, types, unused code check and tests, but not `fmt-check-ts`, which is in the group `format`.

> [!IMPORTANT]
> **Decision required.** Choose whether the full local and pull request checks should both include Hawk or leave it as a separate command. Hawk needs its own compiler toolchain. The current split means a successful pull request can still fail the full local check.

## Proposed change and verification

- Define membership once through recipe dependencies. Keep commands in leaves and keep build profiles separate from check tiers. See [kb/proposals/project-boilerplate.md](../proposals/project-boilerplate.md#compose-recipes-from-leaves)
- Compare the checks in all CI jobs with those in the full local run. For each scope, verify that the routine and deep checks share only prerequisites and together cover the full set
- Run with one worker and several workers. Check that a failed prerequisite runs once, blocks only its dependents and leaves diagnostics for each independent failure
