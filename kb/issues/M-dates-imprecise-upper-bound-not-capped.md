# Imprecise date upper bound not capped at present

> [!IMPORTANT]
> **Decision required.** v1 keeps the full calendar range of an uncertain date, while v0 caps the upper bound at today. Capping matches v0 and excludes future sampling dates, but makes the result depend on the date of the run. Options are under "Approaches": cap at today (A1), cap at today with a warning (A2), reject a future upper bound (A3), keep the full range (A4), or a flag that selects the behavior (A5). Only uncertain dates whose range reaches past the date of the run are affected.

v0 [`ambiguous_date_to_date_range()`](../../packages/legacy/treetime/treetime/utils.py#L345) (`#ambiguous_date_to_date_range`) caps the upper bound of an uncertain date range at today's date (line 396). v1 [`determine_date_range()`](../../packages/treetime-utils/src/datetime/parse_uncertain_date.rs#L45-L80) (`#determine_date_range`) returns the full calendar range without capping.

A date like `2026-XX-XX` produces range `[2026-01-01, 2026-12-31]` in v1. If parsed before December 31, v0 would cap the upper bound at today, producing a narrower range. v1 keeps the full year.

## Affected commands

- `clock` - [`assign_dates()`](../../packages/treetime/src/clock/assign_dates.rs#L12-L49) (`#assign_dates`) uses `DateConstraint::mean()` for regression. A future upper bound shifts the midpoint forward.
- `timetree` - [`load_date_constraints()`](../../packages/treetime/src/clock/date_constraints.rs#L14) (`#load_date_constraints`) converts the range to `Distribution::range()` ([date_constraints.rs#L85](../../packages/treetime/src/clock/date_constraints.rs#L85)). A future upper bound widens the uniform prior, allowing the optimizer to place the node in the future.

## Science background

Molecular clock inference assumes leaf sample dates are known. Imprecise dates (e.g. `2020-XX-XX`) represent collection date uncertainty, not future sampling. A sample collected in 2026 cannot have been collected on 2026-12-31 if today is 2026-03-15. Capping at today is scientifically correct for leaf dates.

For internal node date constraints (rare in practice), the argument is weaker. An internal node date constraint represents a calibration point, and the full calendar range may be appropriate.

## Approaches

### A1. Cap at today (v0 parity)

Cap the upper bound at today in [`read_date()`](../../packages/treetime-io/src/dates_csv.rs#L141-L189) (`#read_date`) after parsing an uncertain date. Straightforward v0 parity. Introduces a non-determinism source (output depends on execution date).

### A2. Cap at today with warning

Same as A1, but emit a warning when capping occurs. Makes the behavior visible to users. Preferred over silent capping.

### A3. Hard error on future upper bound

Reject uncertain dates whose resolved upper bound exceeds today. Strictest option. Breaks workflows where users intentionally specify wide ranges spanning the present.

### A4. No cap, accept the difference

Keep v1 behavior. The full calendar range is the literal interpretation of the input. For dates far in the past (the common case), capping has no effect. For recent dates, the difference between `2026-03-15` and `2026-12-31` as an upper bound is small relative to typical date uncertainty in phylogenetic datasets.

### A5. Configurable via CLI flag

Add a flag (e.g. `--cap-uncertain-dates`) controlling behavior. Adds complexity for a rare edge case.

## Recommendation

A2 (cap with warning) matches v0 behavior, is scientifically defensible for leaf dates, and the warning makes the non-obvious behavior visible. The implementation point is [`read_date()`](../../packages/treetime-io/src/dates_csv.rs#L141-L189) in `dates_csv.rs`, where the `DateValue::Uncertain` values from uncertain parsing can be clamped before returning.

## Proposed implementation plan

The plan stops at the open decision; implement the approved approach.

1. A1, A2, A3: pass the reference date into parsing instead of reading the clock inside it: add a `today: NaiveDate` field to `DateParserOptions`, set once from the system clock in the command layer (`packages/app-commands`), so tests set a fixed date. In `read_date()`, before conversion to numeric dates, cap the calendar end at `today` for ranges that include today (A1), cap and log a warning with the sample name and the original range (A2), or return an error that names the sample, the range, and today (A3). Leave exact dates unchanged and explicit numeric ranges unchanged for parity (v0 `packages/legacy/treetime/treetime/utils.py#L322-L324`). A1 and A2 need a rule for ranges entirely in the future: capping only the end would invert them
2. A4: delete this issue's decision block, write the difference from v0 into `kb/decisions/` with user approval, and delete the issue
3. A5: as A1 or A2 behind a `bool` flag in the shared date arguments, with the help text that names the dependence on the run date
4. Tests (A1 and A2), `rstest` table in `packages/treetime-io/src/__tests__/` with a fixed `today` of 2026-03-15: `2026-XX-XX` gives `[2026-01-01, 2026-03-15]`, `2025-XX-XX` is unchanged, `2026-03-XX` gives `[2026-03-01, 2026-03-15]`, and an uncertain date entirely after today (`2027-XX-XX`) gives the behavior of the chosen approach (oracle: v0 `ambiguous_date_to_date_range()`, `packages/legacy/treetime/treetime/utils.py` line 396)
   For A3, expect rejection for each range that extends past today.
5. Validate: `just test-rs`, `just lint-rs`, `just generated-check` for A5; compare the affected dates against the chosen rule
