# A year-month date spans its whole month

Automatic date reading reads a cell with a year and a month but no day, such as `2024-07` or `2024-7`, as an uncertain date from the first to the last day of that month: 1 to 31 July 2024. TreeTime 0.x reads the same cell as the exact date 1 July 2024.

**Type**: Scientific input change from v0.

**Status**: Approved by the maintainer team, Mon 28 Dec 2026.

## Readings

| Cell | Reading |
| --- | --- |
| `2024-07`, `2024-7` | uncertain date, 1 to 31 July 2024 |
| `2024/07`, `07-2024`, `2024-07-XX` | the same month (unchanged) |
| `2024/7`, `7-2024`, `7/2024`, `2024-7-XX` | the same month: a month in an uncertain date has one or two digits, as in an exact date such as `2024-7-23` |
| `2024-007` | exact date 7 January 2024, day 7 of the year |
| `2024-07` with `--date-format %Y-%j` | exact date 7 January 2024: the given format is tried before the built-in formats and reads a day of the year with one to three digits |
| `2024.7` | numeric date 2024.7: a number is read before every calendar form |

Automatic reading takes a day of the year only with three digits, the ISO 8601 ordinal date `YYYY-DDD`. A hyphen with one or two digits after the year is a month. Before this rule, the built-in day-of-year format `%Y-%j` came before the year-month form, and chrono reads one to three digits for `%j`, so `2024-07` became 7 January 2024.

The clock fit uses the middle of the range (16 July 2024 for `2024-07`); the time tree uses the whole range as the sampling date interval.

This record does not set the reading of a month outside 1 to 12, such as `2024-13`: the reader treats it as every other out-of-range part of an uncertain date.

## Rationale

- A year and a month state that the sample was taken in that month. The range carries this uncertainty into the time tree; one exact day claims a precision that the data does not have
- TreeTime already read `2024/07`, `07-2024` and `2024-07-XX` as the whole month, so the reading no longer depends on the separator
- augur reads `2024-07` and `2024-7` as the whole month: `get_numerical_date_from_value()` matches `<year>-<month>` with `RE_YEAR_MONTH_ONLY` [[src](https://github.com/nextstrain/augur/blob/78ecaeda1c166e1e937ef013d47467d579445237/augur/dates/__init__.py#L163-L172)] and reads it as `<year>-<month>-XX` [[src](https://github.com/nextstrain/augur/blob/78ecaeda1c166e1e937ef013d47467d579445237/augur/dates/__init__.py#L232-L234)]

## Difference from v0

v0 `parse_dates()` reads a cell that is not a number with `pandas.to_datetime()` [`packages/legacy/treetime/treetime/utils.py#L328-L331`](../../packages/legacy/treetime/treetime/utils.py#L328-L331). With pandas 3.0.5 of the v0 environment, this reads `2024-07`, `2024-7`, `2024/7` and `7-2024` as 1 July 2024, 00:00. `numeric_date()` [`packages/legacy/treetime/treetime/utils.py#L146-L164`](../../packages/legacy/treetime/treetime/utils.py#L146-L164) then gives the exact date 2024.498634, the noon of 1 July.

v1 gives the range 2024.498634 to 2024.580601 (the noons of 1 and 31 July). Its lower end equals the v0 date. The clock value, the middle of the range, is 15 days later than the v0 date.

In the bundled data, only `data/sc2/5100` has year-month dates: 35 samples with 21 values from `2020-01` to `2025-12`. No bundled date has a one-digit month.

## Implementation

- `fn parse_date()` and its table of built-in formats [`packages/treetime-utils/src/datetime/parse_date.rs`](../../packages/treetime-utils/src/datetime/parse_date.rs): each built-in format can have a shape that the cell must match; `%Y-%j` has the shape of a hyphen and three digits at the end. The table is private, so `parse_date()` is the one parser of the built-in formats. `parse_date_with_formats()` tries only the formats of the caller, without shapes, as `--date-format` does
- `date_format_to_regex()` [`packages/treetime-utils/src/datetime/format_to_regex.rs`](../../packages/treetime-utils/src/datetime/format_to_regex.rs): `%m` of an uncertain date is two digits or `X`, or one digit
- `fn read_date()` [`packages/treetime-io/src/dates_csv.rs`](../../packages/treetime-io/src/dates_csv.rs): a number from 1000 to 3000, then a calendar date, then any number, then an uncertain date, then a range of two dates, then a numeric range `[a:b]`
- Tests: `packages/treetime-io/src/__tests__/test_dates_csv.rs`, `packages/treetime-utils/src/datetime/__tests__/parse_uncertain_date.rs`
