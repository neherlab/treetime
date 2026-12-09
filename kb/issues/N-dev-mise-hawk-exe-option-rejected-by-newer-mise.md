# `mise install` on the host fails on the `exe` option of the hawk pin

## Summary

`.config/mise.toml` pins hawk as `"github:astral-sh/hawk" = { version = "0.1.14", exe = "cargo-hawk" }`. mise 2026.10.17 rejects the option, so `mise install` in a checkout stops for hawk with an error and installs every other tool. The build image installs hawk without the error, because it runs mise 2026.9.10, the `min_version` of `.config/mise.toml`.

## Evidence

`mise install` with mise 2026.10.17 on Linux x64, Thu 10 Dec 2026:

```
github:astral-sh/hawk@0.1.14: github:astral-sh/hawk: option `exe` is not used by the github backend
hint: Remove it, or check the spelling against the backend's documented options
```

## Resolution

- Find the option of the mise github backend that names the installed binary in the current mise release, and write the pin so that both 2026.9.10 and the current mise install `cargo-hawk`, or raise `min_version` and the mise of the image together. The change edits a tool pin, so it carries a refreshed `dev/kache-input-audit.toml` and a new image
