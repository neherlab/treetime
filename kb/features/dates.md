# Date Parsing

- [x] Float dates (e.g. 2012.15)
- [x] ISO format (YYYY-MM-DD)
- [/] Date ranges: v1 reads two calendar dates with a separator, such as `2020-01-01/2020-06-30`
  - [ ] Numeric range `[2013.2:2013.7]` of v0 ([packages/legacy/treetime/treetime/utils.py#L320-L327](../../packages/legacy/treetime/treetime/utils.py#L320-L327)): `fn read_date()` ([packages/treetime-io/src/dates_csv.rs#L141-L189](../../packages/treetime-io/src/dates_csv.rs#L141-L189)) matches no notation and treats the sample as undated, without an error ([kb/issues/M-dates-numeric-range-read-as-missing-date.md](../issues/M-dates-numeric-range-read-as-missing-date.md))
- [x] Custom name/date column selection
- [x] Imprecise dates (YYYY-XX-XX) ([kb/issues/M-dates-imprecise-upper-bound-not-capped.md](../issues/M-dates-imprecise-upper-bound-not-capped.md))
- [x] Auto-detect column names
