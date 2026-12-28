# macOS CLI unsigned and not notarized

## Summary

The CLI of the nightly releases is not signed by a registered developer and not notarized, so Gatekeeper blocks a downloaded binary until the user clears its quarantine attribute. The CLI is also two separate files for x86_64 and arm64, so users can pick the wrong one and run it under Rosetta.

## Evidence

- `dev/publish-nightly` tells users in the release notes to run `xattr -d com.apple.quarantine <file>` when macOS refuses the CLI.
- Release targets `x86_64-apple-darwin` and `aarch64-apple-darwin` in `dev/cross/targets`.

> [!IMPORTANT]
> **Decision required.** Notarization needs an Apple Developer account (yearly fee) with a Developer ID certificate, stored as CI secrets. Options: notarize the CLI; or keep it unsigned and document the steps to open it.

## Potential solutions

- Developer ID signing with the hardened runtime and notarization in the CLI release workflow.
- A universal2 build (both architectures in one file) of the CLI.

## Proposed implementation plan

No universal2 build exists today (no `lipo` or `universal` target in `dev/` or `.github/`). Signing depends on the open decision above; the universal2 build does not.

1. **Universal2 build.** After the two darwin builds in the release workflow, join them with `lipo -create` into one asset and upload it instead of the two. Validate with `lipo -archs` on the output and a run on `macos-15-intel` and an Apple Silicon runner in `compat-macos`
2. **Option A, notarize.** Store the Developer ID certificate and an App Store Connect API key as CI secrets, sign the CLI with `codesign --options runtime`, and notarize it with `xcrun notarytool submit --wait` (zipped). Validate with `spctl --assess --type execute` in CI
3. **Option B, stay unsigned.** Document on the installation page how to clear the quarantine attribute of the CLI (`xattr -d com.apple.quarantine`)
