# The package manager version differs from the installed Bun version

`package.json` declares `bun@1.4.3`. `.config/mise.toml` selects `1.4.5`. Tools that follow `packageManager` receive a different version from the development image.

## Resolution and verification

Use the resolved Bun version for both declarations. Check their equality with the existing TypeScript version check. Verify that a change of either declaration alone fails.
