# A range of week dates never reads as a date

The range reader `fn parse_date_range()` in [packages/treetime-utils/src/datetime/parse_date.rs](../../packages/treetime-utils/src/datetime/parse_date.rs) has the date shape `\d{4}-W\d{2}-7` with the chrono format `%Y-W%W-7`. chrono needs a weekday field to resolve a week number, and the literal `7` is no field, so every bound fails with "input is not enough for unique date and time". A cell such as `2024-W01-7/2024-W03-7` is therefore an invalid date: the run stops unless `--allow-invalid-dates` is given, with the reason `2024-W01-7 is not a calendar date (input is not enough for unique date and time)`.

Evidence (Mon 28 Dec 2026): a probe parsed `<year>-W<week>-7` with `%Y-W%W-7` for the years 1900 to 2100 and the weeks 00 to 54, and no cell gave a date. The built-in single-date format `%Y-W%W-%w` reads weekdays 0 to 6 (Sunday is 0), so `2024-W01-7` is no single date either. No metadata file in `data/` has a week date.

> [!IMPORTANT]
> **Decision required.** The reading of a week-date range is not set. Options:
>
> - Remove the shape. Such a cell then matches no date notation and reads as no date, without a message
> - Read each bound as an ISO 8601 week date, `%G-W%V-%u`: `2024-W01-7` is Sunday 7 January 2024. The single-date reader then needs the same notation, so that a range and its bounds read alike
> - Read each bound with `%Y-W%W-%u`, the week numbering of the built-in `%Y-W%W-%w` (weeks from the first Monday of the year), where `7` is Sunday

## Fix direction

Change the shape in `fn create_date_range_shapes()` by the chosen option, and add one row to `fn test_date_read_calendar_range()` in [packages/treetime-io/src/__tests__/test_dates_csv.rs](../../packages/treetime-io/src/__tests__/test_dates_csv.rs) with the expected reading.
