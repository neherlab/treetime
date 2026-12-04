# A typing test of the records control times out under host load and types into the next test

`packages/app-ui/src/analysis/__tests__/test_records_control.test.tsx` fails when the host is under heavy load. The test "editing the fields of an entry writes them to that entry" types three fields with `userEvent` and exceeds the 5 s limit of a test. Its typing continues after the timeout and reaches the DOM of the next test, so "clearing an optional field leaves it out of the entry" then fails with an extra `sites: ["37"]` in the entry.

## Evidence

- `just test-ts` on a host with a load of 25 to 40: both tests fail
- `just test-ts` at a load of about 14: all 889 tests pass, on two commits whose difference does not touch `app-ui`

## Mechanism

`user.type()` types one character per event-loop turn, so the time of the test grows with the host load. A timeout ends the test, but not the pending `userEvent` work, which keeps typing into the shared `document`.

## Validation

`just test-ts` passes with the host under the load of a parallel `just test-rs`, and a test that runs past its limit leaves the next test unchanged: the typing of one test ends before the next test renders.
