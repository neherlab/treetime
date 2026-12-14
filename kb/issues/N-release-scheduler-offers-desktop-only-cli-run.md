# The nightly scheduler offers a desktop-only run that selects the CLI

At `ae8f2977b`, `.github/workflows/schedule-nightly.yml` on `master` offers `only: desktop`. The called `.github/workflows/nightly.yml` on `rust` ignores `only` and runs the CLI workflow if the revision qualifies. No job packages the desktop app.

## Resolution and verification

Align the dispatcher choices with the published products when maintaining the scheduler. Verify the manual input list and the scheduled call independently. Keep the existing caller working until the dispatcher changes.
