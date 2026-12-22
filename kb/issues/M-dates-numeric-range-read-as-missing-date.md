# Numeric date ranges are read as missing dates without a message

v0 reads a date range in numeric dates, such as `[2013.2:2013.7]`, as the bounds of an uncertain sampling date ([packages/legacy/treetime/treetime/utils.py#L320-L327](../../packages/legacy/treetime/treetime/utils.py#L320-L327)). v1 does not read this form:

- `fn read_date()` ([packages/treetime-io/src/dates_csv.rs#L141-L189](../../packages/treetime-io/src/dates_csv.rs#L141-L189)) tries a number, a calendar date, an uncertain date, and a range of two calendar dates. `fn create_date_range_regexes()` ([packages/treetime-utils/src/datetime/parse_date.rs#L96](../../packages/treetime-utils/src/datetime/parse_date.rs#L96)) has no pattern for numeric dates, so `read_date()` returns no date
- `fn DateRows::pair()` ([packages/app-commands/src/commands/shared/dates_input.rs#L93-L98](../../packages/app-commands/src/commands/shared/dates_input.rs#L93-L98)) drops rows without a date, and no message names them

The sample then enters `clock` and `timetree` as undated, and the user does not learn that its date range was ignored. The same holds for every other date text that v1 cannot read.

The `num_date` column of several bundled datasets uses this form, for example 11 of the 20 rows of `data/rsv/a/20/metadata.tsv`. A run meets it when that column is the date column.

> [!IMPORTANT]
> **Investigation required.** The behavior is traced in the source and not reproduced. Run `treetime clock` on `data/rsv/a/20` with `num_date` as the date column and list the tips that it treats as undated.

## Fix

- Read `[<numeric date>:<numeric date>]` in `read_date()` as `DateValue::Range`
- Report date values that are present and match no notation, with the sample names, so that a missing date and an unreadable one can be told apart

## Validation

- `[2013.2:2013.7]` gives the bounds 2013.2 and 2013.7, as in v0
- An empty value stays a missing date without a message
