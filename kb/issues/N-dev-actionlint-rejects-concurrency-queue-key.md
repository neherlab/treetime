# The pinned actionlint rejects the `queue` key of `concurrency`

## Summary

GitHub Actions accepts `queue: max` in a `concurrency` block: pending runs of the group wait in a queue, and a newer pending run no longer cancels an older one. `deploy-site.yml` (two jobs) and `preview-comment.yml` use it. actionlint 1.7.12, pinned in `.config/mise.toml` and run by the `lint-workflows` recipe of the `justfile`, does not know the key and reports `unexpected key "queue" for "concurrency" section. expected one of "cancel-in-progress", "group"`.

## Current mitigation

`.github/actionlint.yaml` ignores this message, file by file, for `deploy-site.yml` and `preview-comment.yml`. A new workflow that uses `queue` fails the lint until it gets its own entry in that file.

## Fix direction

- When an actionlint release supports the key, raise the pin in `.config/mise.toml` (and `.config/mise.lock`) and delete the ignores
- Until then, one entry with a glob key, such as `.github/workflows/*.yml`, covers every workflow; actionlint matches the `paths` keys as glob patterns (`docs/config.md` of actionlint 1.7.12)

## Evidence

- Upstream support is the open pull request [rhysd/actionlint#654](https://github.com/rhysd/actionlint/pull/654) (open on Fri 4 Dec 2026); 1.7.12 is the latest release
