# The settings panel writes "1 file paths"

Under a settings group with one output path, such as "Tree building" with `--build-tree` on, the web app shows "1 file paths, set by the app for each run". The text comes from `{outputs.length} file paths` in `packages/app-web/src/analysis/SettingsPanel.tsx`, which uses the plural for every count.

## Fix direction

Choose "file path" or "file paths" from the count.
