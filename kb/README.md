# Knowledge Base

Shared knowledge base (KB). AI agents and humans collaborate here: documenting progress, tracking issues, recording design decisions, and maintaining project knowledge.

> 💡 ## LLM wiki pattern
>
> This knowledge base follows the [LLM wiki](https://gist.github.com/karpathy/442a6bf555914893e9891c11519de94f) pattern: raw source material is compiled by AI agents into structured, cross-linked knowledge articles. The organizing structure is human-defined. AI maintains content within that structure.

## Motivation

- AI continuity. Sessions start with zero memory. KB persists decisions, defects, and findings so knowledge compounds instead of being rediscovered.
- Human onboarding. Synthesized view of algorithms, design rationale, open problems, and research context.
- Multi-agent coordination. Parallel agents working on different issues share state through issues, decisions, and proposals.
- Scientific rigor. Math-heavy phylogenetics code requires tracking what is correct, what diverges from theory, and what diverges from the reference implementation.
- Preventing rework. Known issues and errata prevent re-investigating solved problems or re-introducing fixed bugs.
- Decision traceability. Scientific and large design choices are documented with rationale. Commit messages, code, and tests explain the other choices.

## Directories

| Directory                  | Description                                                                                                                                                                                                                                               |
| -------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| [`algo/`](algo/)           | Algorithm documentation: scientific background, implementation status, v0/v1 locations                                                                                                                                                                    |
| [`decisions/`](decisions/) | Scientific and large design choices with rationale, one file per choice. See [Decision files](#decision-files)                                                                                                                                   |
| [`features/`](features/)   | Feature parity checklist: `[x]` done, `[/]` partial, `[ ]` not done                                                                                                                                                                                       |
| [`issues/`](issues/)       | Concrete problems. Severity-prefixed (H/M/N). The working list agents consult before domain work. PREFER independent issues, but entangled problems may share a file when splitting would lose clarity                                                    |
| [`proposals/`](proposals/) | Undecided design documents analyzing a problem space with options and tradeoffs. Source material for issues -- every actionable item in a proposal must be extracted into a separate issue so it is not lost when the proposal is no longer actively read |
| [`reports/`](reports/)     | Research reports on algorithms, optimization methods, and implementation analysis                                                                                                                                                                         |
| [`v0-errata/`](v0-errata/) | Defects in v0 that v1 correctly avoids (2+ evidence sources required)                                                                                                                                                                                     |

## Structure

[PRINCIPLES.md](PRINCIPLES.md) describes the design goals for the core and its adapters. [TRIAGE.md](TRIAGE.md) lists the issues chosen for the next work, grouped by their next step (decision, research, fix). Use the feature inventory and the source to check which parts are implemented.

The directories contain AI-maintained knowledge derived from source code, the v0 reference implementation, papers, and human decisions. Check current behavior against the source and, when necessary, a run. For intent, check the specification or the approval of the decision. For scientific correctness, check the derivation and an independent reference.

The knowledge base holds prose and data only -- no executable code. Scripts, notebooks, and helper programs belong in [`test_scripts/`](../test_scripts/) (Python research code) or [`dev/`](../dev/) (development scripts).

## Taxonomy

Every work item falls into exactly one category:

| Category                        | Directory                                                                     | Scope                                                               |
| ------------------------------- | ----------------------------------------------------------------------------- | ------------------------------------------------------------------- |
| Implemented, same behavior      | [`algo/`](algo/), [`features/`](features/)                                    | Feature with equivalent behavior to v0 or design spec               |
| Implemented, different behavior | [`decisions/`](decisions/)                                                    | Scientific divergence from v0 or removal (see Decision files)       |
| Implemented, other difference   | None: commit message, code, tests                                             | Output format, naming, library, UI, or code structure change        |
| Not yet done                    | [`issues/`](issues/), [`algo/unimplemented.md`](algo/unimplemented.md)        | Bugs, missing features, stubs, unused flags, behavioral differences |
| New in v1                       | [`proposals/`](proposals/) (pre-impl), [`decisions/`](decisions/) (post-impl) | Feature not in v0 or design specs (see Decision files)              |
| v0 defective, v1 correct        | [`v0-errata/`](v0-errata/)                                                    | v0 defect that v1 does not reproduce                                |

### Decision rules

- Feature working with same results: [`features/`](features/) `[x]`, algorithm in domain file
- Feature working with different scientific results: [`decisions/`](decisions/) (one file with rationale)
- Scientific feature or command intentionally removed: [`decisions/`](decisions/) (one file with rationale)
- Other implemented difference from v0 (output format, naming, library, UI, code structure): no KB entry; the commit message holds the reason
- Feature missing, stubbed, or broken: [`issues/`](issues/) (severity-prefixed file). If algorithmic, also in [`algo/unimplemented.md`](algo/unimplemented.md)
- Design-spec feature not yet implemented: [`issues/`](issues/) (severity-prefixed file)
- New v1 feature: [`proposals/`](proposals/) pre-implementation, then [`decisions/`](decisions/) post-implementation only for a large design choice
- v0 behavior wrong, v1 correct: [`v0-errata/`](v0-errata/) (one file with evidence)

### Decision files

A decision file records a choice that a reader must know to trust a TreeTime result or to plan a large change. Two kinds of choice qualify:

- Scientific choices: a change to a scientific result, model, estimator, numerical method, approximation, or scientific default, including every difference from v0, augur, or auspice in a scientific output
- Large design choices: choices that shape many crates or the whole product and cost much to undo, such as the graph model, the partition system, dense and sparse sequences, or a new or removed command

Other choices, such as code structure, names, types, library choice, output layout and number format, schema conventions, UI behavior, and performance techniques, keep their reason in the code, the tests, the commit message, or the project rules. A file for every small choice hides the few that matter. A new decision file or a change to a scientific choice requires maintainer approval. The presence of a file alone does not show approval.

### Severity (issues only)

| Prefix | Severity   | Criteria                                                                                         |
| ------ | ---------- | ------------------------------------------------------------------------------------------------ |
| `H-`   | High       | Crashes, data loss, incorrect scientific results, or blocked required behavior                   |
| `M-`   | Medium     | Incorrect behavior under bounded conditions or a specified capability gap                        |
| `N-`   | Negligible | Documentation, test, maintainability, or presentation defect with no demonstrated runtime effect |

Derive severity from specification language, user requirements, external evidence, or demonstrated impact. If the evidence does not distinguish a severity, do not infer one from assumed usage frequency.

### Proposal lifecycle

- Proposal records the problem space, design axes, options, and tradeoffs.
- Extract every actionable item into a separate issue. Keep open design questions in their issues until the required decisions are approved.

### Issue lifecycle

- An issue records the problem, its locations, the fix direction, and the validation plan when one is known. It is the unit of work an agent or developer picks up
- Open design questions stay in the issue until the required decisions are approved. Mark them with a `> [!IMPORTANT]` block that starts with **Decision required.** and states the conflict, the options, and the evidence without choosing an option
- Mark a claim that lacks evidence (an unreproduced defect, an unmeasured cost, an unverified contract) with a `> [!IMPORTANT]` block that starts with **Investigation required.** and names the evidence to collect
- Mark statements that code changes may have made stale with a `> [!WARNING]` block that starts with **Needs review.** and gives the evidence
- Delete the issue when it is fully resolved. On partial resolution, update it to describe the remaining work
