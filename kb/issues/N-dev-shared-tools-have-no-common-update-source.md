# Shared development tools have no common update source

TreeTime and TreeKnit keep separate copies of the lint libraries and check scripts. A fix in one copy can leave the same defect in the other. Some differences express project policy, so copying whole directories can also overwrite valid settings.

> [!IMPORTANT]
> **Decision required.** Choose how to distribute common changes. A versioned snapshot keeps an ordinary checkout self-contained but needs an update and comparison step. Independent copies avoid that step but require a separate search for each missed fix.

## Proposed change and verification

- Compare `dev/lints/`, `dev/run-checks` and `dev/review-suppressions`. Separate project policy from code that should give the same result in both repositories. See [kb/proposals/project-boilerplate.md](../proposals/project-boilerplate.md#maintain-one-implementation)
- Apply one shared lint fix in both repositories. Check that each project keeps its own policy, a local edit to shared code is detected before replacement and a clean checkout can verify its copy offline
